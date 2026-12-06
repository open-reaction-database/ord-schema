# Copyright 2026 Open Reaction Database Project Authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Derives every artifact in a tree from an ord-data checkout, in dependency order.

Runs the ``derive_*`` scripts in four stages, each after the last has succeeded:

1. projections, from the checkout's datasets;
2. structures and arrivals, from the projections;
3. pivots, from the projections;
4. occurrences, from the pivots.

The first two stages run ``--jobs`` processes at once, one input file each, largest
first. Each is held to one Arrow thread (``OMP_NUM_THREADS=1``), and RDKit is
single-threaded, so the stage uses ``--jobs`` cores. Pivots and occurrences each run as
one process over the whole tree, where DuckDB takes every core. No stage runs beside
another, so the machine carries one level of parallelism at a time.

A per-file run passes ``<root>/[a]b/<file>.parquet`` as its pattern: the bracket is a
wildcard to ``base.glob_root``, so the root stays above the two-hex shard directory and
the output lands where a whole-tree run would write it. A pattern naming the file
directly would root at the shard and drop it from the output path.

Every run writes its output to a log under ``--log_dir``. Exits non-zero, before the
next stage, if any run in a stage fails.
"""

import argparse
import concurrent.futures
import os
import pathlib
import subprocess
import sys
import tempfile
import time

_SCRIPTS = "ord_schema.artifacts.scripts"
_PER_FILE_MODULES = {
    "projections": "derive_projection",
    "structures": "derive_structures",
    "arrivals": "derive_arrivals",
}


def _shard_pattern(path: pathlib.Path) -> str:
    """Returns a pattern matching only ``path`` that keeps its shard in the output.

    Args:
        path: A file at ``<root>/<shard>/<file>.parquet``.

    Returns:
        ``<root>/[<shard's first character>]<rest of shard>/<file>.parquet``.
    """
    shard = path.parent.name
    return str(path.parent.parent / f"[{shard[0]}]{shard[1:]}" / path.name)


def _largest_first(pattern_root: pathlib.Path) -> list[pathlib.Path]:
    """Returns the Parquet files one shard below ``pattern_root``, largest first."""
    return sorted(
        pattern_root.glob("*/*.parquet"), key=lambda p: p.stat().st_size, reverse=True
    )


def _per_file(
    root: pathlib.Path,
    kind: str,
    path: pathlib.Path,
    extra: list[str],
) -> tuple[str, list[str]]:
    """Returns the label and command that derive one input file's artifact.

    Args:
        root: The artifact tree.
        kind: The artifact kind, which names both its directory and its script.
        path: The input file.
        extra: Further arguments for the script.

    Returns:
        ``(label, command)``, the label naming the kind and the input file.
    """
    command = [
        sys.executable,
        "-m",
        f"{_SCRIPTS}.{_PER_FILE_MODULES[kind]}",
        f"--input_pattern={_shard_pattern(path)}",
        f"--output_dir={root / kind}",
        *extra,
    ]
    return f"{kind}/{path.parent.name}/{path.name}", command


def _run(
    label: str, command: list[str], log: pathlib.Path, env: dict[str, str]
) -> bool:
    """Runs one derive command, writing its output to ``log``.

    Args:
        label: What the command derives, for the progress line.
        command: The command and its arguments.
        log: File to write the command's stdout and stderr to.
        env: The command's environment.

    Returns:
        True if the command exited zero.
    """
    start = time.monotonic()
    with log.open("w", encoding="utf-8") as output:
        # S603: the commands are this script's own, over paths the caller named.
        result = subprocess.run(  # noqa: S603
            command, stdout=output, stderr=subprocess.STDOUT, env=env, check=False
        )
    elapsed = time.monotonic() - start
    status = "ok" if result.returncode == 0 else f"FAILED (see {log})"
    print(f"{status} {label} {elapsed:.0f}s", flush=True)
    return result.returncode == 0


def _stage(
    name: str,
    runs: list[tuple[str, list[str]]],
    jobs: int,
    log_dir: pathlib.Path,
    env: dict[str, str],
) -> None:
    """Runs a stage's commands ``jobs`` at a time and exits if any of them failed.

    Every command runs to its end, so one failure leaves the stage's other outputs
    written; the exit comes after the last.

    Args:
        name: The stage's name, for the summary line.
        runs: ``(label, command)`` pairs; labels are unique within the stage and
            name each run's log file.
        jobs: How many commands to run at once.
        log_dir: Directory to write each command's log to.
        env: The commands' environment.
    """
    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = [
            executor.submit(
                _run, label, command, log_dir / f"{label.replace('/', '-')}.log", env
            )
            for label, command in runs
        ]
        failures = sum(not future.result() for future in futures)
    elapsed = time.monotonic() - start
    print(
        f"== {name}: {len(runs) - failures} of {len(runs)} ok in {elapsed:.0f}s",
        flush=True,
    )
    if failures:
        sys.exit(1)


def derive(args: argparse.Namespace) -> None:
    """Runs the four stages over the tree.

    Args:
        args: Parsed arguments, read for ``ord_data``, ``root``, ``index``, ``jobs``,
            ``force``, and ``log_dir``.
    """
    root = pathlib.Path(args.root).expanduser()
    ord_data = pathlib.Path(args.ord_data).expanduser()
    index = pathlib.Path(args.index).expanduser()
    log_dir = pathlib.Path(args.log_dir or tempfile.mkdtemp(prefix="derive_tree-"))
    log_dir.mkdir(parents=True, exist_ok=True)
    print(f"logs in {log_dir}", flush=True)
    force = ["--force"] if args.force else []
    single_threaded = {**os.environ, "OMP_NUM_THREADS": "1"}

    sources = _largest_first(ord_data / "data")
    if not sources:
        sys.exit(f"no Parquet datasets under {ord_data / 'data'}")
    _stage(
        "projections",
        [_per_file(root, "projections", path, force) for path in sources],
        args.jobs,
        log_dir,
        single_threaded,
    )
    projections = _largest_first(root / "projections")
    runs = []
    for path in projections:
        runs.append(_per_file(root, "structures", path, force))
        runs.append(_per_file(root, "arrivals", path, [f"--index={index}", *force]))
    _stage("structures and arrivals", runs, args.jobs, log_dir, single_threaded)
    pivots = [
        sys.executable,
        "-m",
        f"{_SCRIPTS}.derive_pivots",
        f"--input_pattern={root / 'projections' / '*' / '*.parquet'}",
        f"--output_dir={root / 'pivots'}",
        *force,
    ]
    _stage("pivots", [("pivots", pivots)], 1, log_dir, dict(os.environ))
    occurrences = [
        sys.executable,
        "-m",
        f"{_SCRIPTS}.derive_occurrences",
        f"--pivots_dir={root / 'pivots'}",
        f"--output_dir={root / 'occurrences'}",
        *force,
    ]
    _stage("occurrences", [("occurrences", occurrences)], 1, log_dir, dict(os.environ))


def main() -> None:
    """Parses arguments and derives the tree."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--ord_data", required=True, help="The ord-data checkout")
    parser.add_argument("--root", required=True, help="The artifact tree to derive")
    parser.add_argument(
        "--index",
        required=True,
        help="The index of first commits, from index_arrivals",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=os.cpu_count() or 1,
        help="Single-threaded processes to run at once in the per-file stages",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Rewrite artifacts whose stamps read current",
    )
    parser.add_argument(
        "--log_dir", help="Directory for each run's log; a new temporary one if unset"
    )
    derive(parser.parse_args())


if __name__ == "__main__":
    main()

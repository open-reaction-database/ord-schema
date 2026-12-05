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

"""Counts, column by column, the rows that changed between two artifact trees.

Compares each file present in both trees with its namesake, ignoring footer stamps:

* projections and arrivals match rows on ``reaction_id``;
* structures match rows on ``smiles``;
* pivots match rows on every column but ``element``;
* occurrences are compared as multisets of rows: a row a reaction repeats counts once,
  with its number of copies as the compared value.

Each matched row's value columns are compared by DuckDB hash, struct fields expanded
three levels deep, so a change inside ``provenance.record_created.time`` counts against
that leaf and each struct above it. Lists and maps count as one value. Rows without a
match in the other tree count as only old or only new, and files in only one tree are
listed rather than compared. Columns in only one tree's schema are listed rather than
compared; a struct whose fields changed differs in every row.

Prints one block per artifact kind, one per level or indexed path for pivots and
occurrences, naming only the columns that changed; ``--output`` also writes every
count as JSON.
"""

import argparse
import collections
import json
import pathlib
from typing import Any, NamedTuple

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

_KINDS = ("projections", "structures", "arrivals", "pivots", "occurrences")
_NESTED_KINDS = ("pivots", "occurrences")
_STRUCT_DEPTH = 3


class _Comparison(NamedTuple):
    """How one file differs from its namesake in the other tree."""

    rows: int
    only_old: int
    only_new: int
    columns: dict[str, int]
    columns_only_old: list[str]
    columns_only_new: list[str]


def _literal(value: str) -> str:
    """Returns ``value`` as a SQL string literal."""
    return "'" + value.replace("'", "''") + "'"


def _leaves(
    expression: str, label: str, dtype: pa.DataType, depth: int
) -> list[tuple[str, str]]:
    """Returns ``(label, SQL expression)`` for a column and its struct fields.

    Args:
        expression: SQL selecting the column or field.
        label: Dotted name of the column or field.
        dtype: Its Arrow type.
        depth: How many more struct levels to expand.

    Returns:
        The column itself, then each field below it, depth first.
    """
    leaves = [(label, expression)]
    if pa.types.is_struct(dtype) and depth > 0:
        for field in dtype:
            leaves += _leaves(
                f"struct_extract({expression}, {_literal(field.name)})",
                f"{label}.{field.name}",
                field.type,
                depth - 1,
            )
    return leaves


def _layout(kind: str, schema: pa.Schema) -> tuple[list[str], list[tuple[str, str]]]:
    """Returns the key columns and the compared value columns for an artifact kind."""
    if kind in ("projections", "arrivals"):
        keys = ["reaction_id"]
    elif kind == "structures":
        keys = ["smiles"]
    elif kind == "pivots":
        keys = [name for name in schema.names if name != "element"]
    else:
        return list(schema.names), [("copies", '"copies"')]
    values = []
    for field in schema:
        if field.name not in keys:
            values += _leaves(f'"{field.name}"', field.name, field.type, _STRUCT_DEPTH)
    return keys, values


def _rows(kind: str, path: pathlib.Path) -> str:
    """Returns SQL selecting a file's rows, each repeated occurrence row once."""
    rows = f"read_parquet({_literal(str(path))})"
    if kind == "occurrences":
        # S608: the SQL wraps a literal path, quoted by _literal.
        return f"(SELECT *, count(*) AS copies FROM {rows} GROUP BY ALL)"  # noqa: S608
    return rows


def _compare_files(
    connection: duckdb.DuckDBPyConnection,
    kind: str,
    old: pathlib.Path,
    new: pathlib.Path,
) -> _Comparison:
    """Compares one file with its namesake in the other tree.

    Args:
        connection: DuckDB connection to run the comparison on.
        kind: The artifact kind both files hold.
        old: The file in the old tree.
        new: The file in the new tree.

    Returns:
        Rows matched, rows in only one file, changed rows per column both files hold,
        and the columns only one file holds.

    Raises:
        ValueError: If the files key their rows on different columns.
    """
    old_keys, old_values = _layout(kind, pq.read_schema(old))
    keys, new_values = _layout(kind, pq.read_schema(new))
    if old_keys != keys:
        raise ValueError(f"{old} and {new} key their rows on different columns")
    old_labels = {label for label, _ in old_values}
    new_labels = {label for label, _ in new_values}
    values = [(label, sql) for label, sql in new_values if label in old_labels]
    selected = ", ".join(f'"{key}" AS k{i}' for i, key in enumerate(keys))
    selected += "".join(f", hash({sql}) AS c{i}" for i, (_, sql) in enumerate(values))
    join = " AND ".join(f"o.k{i} IS NOT DISTINCT FROM n.k{i}" for i in range(len(keys)))
    matched = "o.present AND n.present"
    counts = [
        f"count(*) FILTER ({matched})",
        "count(*) FILTER (n.present IS NULL)",
        "count(*) FILTER (o.present IS NULL)",
    ] + [
        f"count(*) FILTER ({matched} AND o.c{i} IS DISTINCT FROM n.c{i})"
        for i in range(len(values))
    ]
    # S608: the SQL is built from the files' own column names and the paths given.
    query = f"""
        WITH o AS (SELECT true AS present, {selected} FROM {_rows(kind, old)}),
             n AS (SELECT true AS present, {selected} FROM {_rows(kind, new)})
        SELECT {", ".join(counts)} FROM o FULL OUTER JOIN n ON {join}
    """  # noqa: S608
    row = connection.execute(query).fetchone()
    assert row is not None  # an aggregate always returns one row
    return _Comparison(
        rows=row[0],
        only_old=row[1],
        only_new=row[2],
        columns={label: row[3 + i] for i, (label, _) in enumerate(values)},
        columns_only_old=sorted(old_labels - new_labels),
        columns_only_new=sorted(new_labels - old_labels),
    )


def compare(old_root: pathlib.Path, new_root: pathlib.Path) -> dict[str, Any]:
    """Compares every artifact kind between two trees.

    Args:
        old_root: The tree as it was, such as a copy of the published build.
        new_root: The tree as derived.

    Returns:
        Per kind, the files only in either tree and, per group (the kind itself, or a
        pivot level or indexed path), files compared, files changed, rows matched, rows
        only in either tree, changed rows per column, and the columns only one tree's
        files hold.

    Raises:
        ValueError: If either tree holds no artifact files, as a mistyped path would.
    """
    for root in (old_root, new_root):
        if not any(next((root / kind).rglob("*.parquet"), None) for kind in _KINDS):
            raise ValueError(f"no artifact files under {root}")
    connection = duckdb.connect()
    report: dict[str, Any] = {}
    for kind in _KINDS:
        old = {
            str(path.relative_to(old_root / kind)): path
            for path in (old_root / kind).rglob("*.parquet")
        }
        new = {
            str(path.relative_to(new_root / kind)): path
            for path in (new_root / kind).rglob("*.parquet")
        }
        groups: dict[str, dict[str, Any]] = collections.defaultdict(
            lambda: {
                "files": 0,
                "files_changed": 0,
                "rows": 0,
                "only_old": 0,
                "only_new": 0,
                "columns": collections.Counter(),
                "columns_only_old": set(),
                "columns_only_new": set(),
            }
        )
        for relative in sorted(old.keys() & new.keys()):
            group = groups[relative.split("/")[0] if kind in _NESTED_KINDS else kind]
            result = _compare_files(connection, kind, old[relative], new[relative])
            group["files"] += 1
            group["rows"] += result.rows
            group["only_old"] += result.only_old
            group["only_new"] += result.only_new
            group["columns"].update(result.columns)
            group["columns_only_old"].update(result.columns_only_old)
            group["columns_only_new"].update(result.columns_only_new)
            if (
                result.only_old
                or result.only_new
                or any(result.columns.values())
                or result.columns_only_old
                or result.columns_only_new
            ):
                group["files_changed"] += 1
        report[kind] = {
            "only_old_files": sorted(old.keys() - new.keys()),
            "only_new_files": sorted(new.keys() - old.keys()),
            "groups": {
                name: {
                    **group,
                    "columns": dict(group["columns"]),
                    "columns_only_old": sorted(group["columns_only_old"]),
                    "columns_only_new": sorted(group["columns_only_new"]),
                }
                for name, group in sorted(groups.items())
            },
        }
    return report


def _print(report: dict[str, Any]) -> None:
    """Prints each group's counts and its changed columns."""
    for kind, result in report.items():
        print(f"== {kind}")
        for side in ("only_old_files", "only_new_files"):
            for path in result[side]:
                print(f"  {side.removesuffix('_files').replace('_', ' ')}: {path}")
        unchanged = 0
        for name, group in result["groups"].items():
            changed = {label: n for label, n in group["columns"].items() if n}
            if not (
                changed
                or group["only_old"]
                or group["only_new"]
                or group["columns_only_old"]
                or group["columns_only_new"]
            ):
                unchanged += 1
                continue
            print(
                f"  {name}: {group['files_changed']} of {group['files']} files changed;"
                f" {group['rows']:,} rows matched, {group['only_old']:,} only old,"
                f" {group['only_new']:,} only new"
            )
            for side in ("columns_only_old", "columns_only_new"):
                for label in group[side]:
                    print(f"    {side.replace('_', ' ')}: {label}")
            for label, count in changed.items():
                print(f"    {label}: {count:,} ({count / group['rows']:.2%})")
        if unchanged:
            print(f"  {unchanged} groups unchanged")


def main() -> None:
    """Compares the trees, prints the counts, and writes them as JSON if asked."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--old", required=True, help="The tree as it was")
    parser.add_argument("--new", required=True, help="The tree as derived")
    parser.add_argument("--output", help="File to write every count to as JSON")
    args = parser.parse_args()
    report = compare(
        pathlib.Path(args.old).expanduser(), pathlib.Path(args.new).expanduser()
    )
    _print(report)
    if args.output:
        pathlib.Path(args.output).write_text(
            json.dumps(report, indent=1), encoding="utf-8"
        )


if __name__ == "__main__":
    main()

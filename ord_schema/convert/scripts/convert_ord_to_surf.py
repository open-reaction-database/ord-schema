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

r"""Converts an ORD Dataset to a SURF file.

Each Reaction becomes one SURF row; see ord_schema.convert.surf for the mapping and the
SURF version it follows. Every field the file would not give back on import is listed
at the end, with the number of reactions that held it.

Example usage::

    python -m ord_schema.convert.scripts.convert_ord_to_surf \
        --input dataset.pb.gz \
        --output dataset.tsv
"""

import argparse
import pathlib
import sys

from ord_schema import datasets
from ord_schema.convert import surf
from ord_schema.logging import get_logger

logger = get_logger(__name__)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert an ORD Dataset to a SURF file."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to the ORD Dataset (*.pb, *.pb.gz, *.pbtxt, *.json, or *.parquet).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output path for the tab-separated SURF file. Defaults to "
        "<input stem>.tsv beside the input.",
    )
    return parser.parse_args(argv)


def _default_output(input_path: pathlib.Path) -> pathlib.Path:
    """Returns <input stem>.tsv, removing a compression suffix first."""
    stem = input_path.name.removesuffix(".gz")
    return input_path.with_name(pathlib.Path(stem).stem + ".tsv")


def main(args: argparse.Namespace) -> None:
    """Entry point for the ORD → SURF converter."""
    input_path = pathlib.Path(args.input)
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    dataset = datasets.load_dataset(input_path, as_dataset=True)
    output_path = (
        pathlib.Path(args.output) if args.output else _default_output(input_path)
    )
    dropped = surf.write_surf(dataset, output_path)
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), output_path)
    if dropped:
        lines = "\n".join(
            f"  {path}: {count} of {len(dataset.reactions)} reaction(s)"
            for path, count in sorted(
                dropped.items(), key=lambda item: (-item[1], item[0])
            )
        )
        logger.warning(
            "The SURF file does not read back as these fields, which were dropped:\n%s",
            lines,
        )


if __name__ == "__main__":
    main(parse_args())

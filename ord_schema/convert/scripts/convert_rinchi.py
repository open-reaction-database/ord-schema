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

r"""Exports the RInChI and RInChIKeys of each reaction in an ORD Dataset.

RInChI is an identifier, not a format for exchanging reactions, and its keys are
hashes, so this converter only exports. Each reaction's RInChI is computed from the RXN
block that :mod:`convert_rxn` exports for it, so it covers the same structures and
roles: reactants, products, and reagents, solvents, and catalysts together as agents,
with an agent salt written as one agent per fragment. Components without a readable
structure are left out, and every reaction is written as a forward reaction, never an
equilibrium.

The output is a tab-separated table with a header row, then one row per reaction:
``reaction_id``, ``rinchi``, ``long_rinchikey``, ``short_rinchikey``, and
``web_rinchikey``. Reactions that cannot be written are skipped with a warning.

Example usage::

    python -m ord_schema.convert.scripts.convert_rinchi \
        --input dataset.pb.gz --output rinchis.tsv
"""

import argparse
import csv
import pathlib
import sys
from collections.abc import Sequence

from ord_schema import atomic_io, datasets
from ord_schema.convert import rinchi
from ord_schema.convert.scripts import convert_reaction_smiles, convert_rxn
from ord_schema.logging import get_logger
from ord_schema.proto import reaction_pb2

logger = get_logger(__name__)

COLUMNS = (
    "reaction_id",
    "rinchi",
    "long_rinchikey",
    "short_rinchikey",
    "web_rinchikey",
)


def rinchi_from_reaction(reaction: reaction_pb2.Reaction) -> rinchi.RInChI:
    """Computes a Reaction's RInChI and RInChIKeys from its exported RXN block.

    Args:
        reaction: Reaction message.

    Returns:
        The RInChI and its keys, for a forward reaction.

    Raises:
        ValueError: If the reaction has no structures to export, or InChI cannot read
            one of them.
    """
    return rinchi.rinchi_from_rxn_block(convert_rxn.rxn_block_from_reaction(reaction))


def write_rinchi_file(
    reactions: Sequence[reaction_pb2.Reaction], path: str | pathlib.Path
) -> int:
    """Writes the RInChI and RInChIKeys of each reaction as a tab-separated table.

    Reactions that cannot be written are skipped with a warning.

    Args:
        reactions: Reactions to write.
        path: Output file.

    Returns:
        The number of reactions written.
    """
    rows = []
    for reaction in reactions:
        try:
            result = rinchi_from_reaction(reaction)
        except ValueError as error:
            logger.warning(
                "Skipping %s: %s", reaction.reaction_id or "a reaction", error
            )
            continue
        rows.append(
            (
                reaction.reaction_id,
                result.rinchi,
                result.long_key,
                result.short_key,
                result.web_key,
            )
        )
    with (
        atomic_io.atomic_path(path) as temp_path,
        pathlib.Path(temp_path).open("w", encoding="utf-8", newline="") as file,
    ):
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    return len(rows)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Export the RInChI and RInChIKeys of each reaction in an ORD "
        "Dataset as a tab-separated table."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="ORD Dataset to export (.pb, .pbtxt, or .json, optionally gzipped, or "
        ".parquet).",
    )
    parser.add_argument("--output", required=True, help="Tab-separated file to write.")
    return parser.parse_args(argv)


def main(args: argparse.Namespace) -> None:
    """Entry point for the RInChI exporter."""
    input_path = pathlib.Path(args.input)
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    if not convert_reaction_smiles.is_dataset_path(input_path):
        logger.error("--input must be an ORD Dataset; RInChI is export-only")
        sys.exit(1)
    dataset = datasets.load_dataset(input_path, as_dataset=True)
    count = write_rinchi_file(dataset.reactions, args.output)
    logger.info(
        "Wrote %d of %d reaction(s) to %s", count, len(dataset.reactions), args.output
    )


if __name__ == "__main__":
    main(parse_args())

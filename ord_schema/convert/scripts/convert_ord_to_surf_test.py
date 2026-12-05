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

"""Tests for convert_ord_to_surf, including a round trip of SURF's example data."""

import collections
import csv
import logging
import math
import pathlib

import pytest

from ord_schema import datasets
from ord_schema.convert.scripts import convert_ord_to_surf, convert_surf_to_ord
from ord_schema.proto import dataset_pb2, reaction_pb2

SURF_DATA = pathlib.Path(__file__).parent / "testdata" / "surf"


def _run(*argv: str) -> None:
    """Runs the CLI."""
    convert_ord_to_surf.main(convert_ord_to_surf.parse_args(list(argv)))


def test_cli_writes_surf_and_reports_dropped_fields(tmp_path, caplog):
    reaction = reaction_pb2.Reaction(reaction_id="r1")
    reaction.setup.vessel.type = reaction_pb2.Vessel.VIAL
    reaction.conditions.temperature.setpoint.CopyFrom(
        reaction_pb2.Temperature(value=25, units=reaction_pb2.Temperature.CELSIUS)
    )
    source = tmp_path / "dataset.pb.gz"
    datasets.save_dataset(dataset_pb2.Dataset(reactions=[reaction]), source)
    with caplog.at_level(logging.INFO):
        _run("--input", str(source))
    with (tmp_path / "dataset.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["rxn_id"] == "r1"
    assert rows[0]["temperature_deg_c"] == "25"
    assert "setup.vessel.type: 1 of 1 reaction(s)" in caplog.text


def test_cli_missing_input(tmp_path, caplog):
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run("--input", str(tmp_path / "missing.pb"))
    assert "Input file not found" in caplog.text


def _read_table(path: pathlib.Path) -> list[dict[str, str]]:
    """Reads a SURF file's non-empty cells."""
    with path.open(encoding="utf-8", newline="") as f:
        return [
            {column: cell for column, cell in row.items() if cell}
            for row in csv.DictReader(f, delimiter="\t")
        ]


def _same_number(column: str, first: str | None, second: str | None) -> bool:
    """Whether two cells hold the same number to float32 precision.

    The original yields are fractions of 1 and the exported ones percentages.
    """
    if first is None or second is None:
        return False
    try:
        scale = 100 if column.endswith("_yield") else 1
        return math.isclose(float(first) * scale, float(second), rel_tol=1e-5)
    except ValueError:
        return False


def _differences(
    original: list[dict[str, str]], exported: list[dict[str, str]]
) -> collections.Counter[str]:
    """Counts the columns whose cells changed, beyond float32 rounding."""
    changed: collections.Counter[str] = collections.Counter()
    for before, after in zip(original, exported, strict=True):
        for column in before.keys() | after.keys():
            first, second = before.get(column), after.get(column)
            if first != second and not _same_number(column, first, second):
                changed[column] += 1
    return changed


@pytest.mark.parametrize(
    ("stem", "expected"),
    [
        (
            "borylation_lit",
            # UNSPECIFIED and UNKNOWN mean no value, which is written as an empty cell.
            {
                "stirring_shaking": 10,
                "product_1_yieldtype": 2,
                "product_2_yieldtype": 2,
            },
        ),
        (
            "minisci_lit",
            {
                # Atmospheres are written as AtmosphereType names: "ar" as "ARGON".
                "atmosphere": 9,
                # The additive is a REAGENT in ORD, so it comes back as reagent_2.
                "additive_1_cas": 6,
                "additive_1_eq": 6,
                "additive_1_smiles": 6,
                "reagent_2_cas": 6,
                "reagent_2_eq": 6,
                "reagent_2_smiles": 6,
                # Spreadsheet-mangled CAS numbers are names; a padded one is fixed.
                "startingmat_1_cas": 1,
                "startingmat_1_name": 1,
                "startingmat_2_cas": 1,
                "startingmat_2_name": 1,
                "product_2_cas": 1,
                # Fractions that sum past 1 are written as shares of their sum.
                "solvent_1_fraction": 3,
                "solvent_2_fraction": 3,
                "concentration_mol_l": 3,
            },
        ),
    ],
)
def test_example_data_round_trip(tmp_path, stem, expected):
    dataset_path = tmp_path / f"{stem}.pbtxt"
    convert_surf_to_ord.main(
        convert_surf_to_ord.parse_args(
            [
                "--input",
                str(SURF_DATA / f"{stem}.txt"),
                "--output",
                str(dataset_path),
                "--yields-as-fractions",
                "--no-validate",
            ]
        )
    )
    surf_path = tmp_path / f"{stem}.tsv"
    _run("--input", str(dataset_path), "--output", str(surf_path))
    original = _read_table(SURF_DATA / f"{stem}.txt")
    assert _differences(original, _read_table(surf_path)) == expected

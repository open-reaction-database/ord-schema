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

"""Tests for convert_surf_to_ord, including agreement with convert_udm_to_ord."""

import logging
import math
import pathlib
import shutil
import xml.etree.ElementTree as ET

import pytest

from ord_schema import datasets, message_helpers, validations
from ord_schema.convert import surf
from ord_schema.convert.scripts import convert_surf_to_ord, convert_udm_to_ord
from ord_schema.proto import reaction_pb2

SURF_DATA = pathlib.Path(__file__).parent / "testdata" / "surf"
DEPOSITOR_FLAGS = [
    "--description",
    "SURF example",
    "--person-name",
    "Test Depositor",
    "--email",
    "depositor@example.com",
    "--created-date",
    "2024-01-15",
]


def _run(*argv: str) -> None:
    """Runs the CLI."""
    convert_surf_to_ord.main(convert_surf_to_ord.parse_args(list(argv)))


def test_cli_writes_a_valid_dataset(tmp_path):
    output = tmp_path / "minisci.pbtxt"
    _run(
        "--input",
        str(SURF_DATA / "minisci_lit.txt"),
        "--output",
        str(output),
        "--yields-as-fractions",
        *DEPOSITOR_FLAGS,
    )
    dataset = datasets.load_dataset(output, as_dataset=True)
    assert dataset.name == "minisci_lit"
    assert dataset.description == "SURF example"
    assert len(dataset.reactions) == 9
    validations.validate_datasets({"minisci": dataset})
    # The file's provenance column is empty, so every reaction names the depositor.
    person = dataset.reactions[0].provenance.record_created.person
    assert (person.name, person.email) == ("Test Depositor", "depositor@example.com")


def test_cli_default_output_and_name(tmp_path):
    source = tmp_path / "borylation.tsv"
    shutil.copy(SURF_DATA / "borylation_lit.txt", source)
    _run(
        "--input",
        str(source),
        "--name",
        "Borylation",
        "--yields-as-fractions",
        *DEPOSITOR_FLAGS,
    )
    dataset = datasets.load_dataset(tmp_path / "borylation.pbtxt", as_dataset=True)
    assert dataset.name == "Borylation"
    assert len(dataset.reactions) == 10


def test_cli_validation_failure_names_the_flags(tmp_path, caplog):
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run(
            "--input",
            str(SURF_DATA / "minisci_lit.txt"),
            "--output",
            str(tmp_path / "out.pbtxt"),
        )
    assert "Validation failed" in caplog.text
    assert "Pass --created-date" in caplog.text
    assert "Pass --description" in caplog.text
    assert "Pass --email" in caplog.text
    assert "UTC offset" not in caplog.text
    assert not (tmp_path / "out.pbtxt").exists()


def test_cli_recent_created_time_needs_an_offset(tmp_path, caplog):
    flags = [*DEPOSITOR_FLAGS[:-1], "2026-12-01T09:00:00"]
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run(
            "--input",
            str(SURF_DATA / "minisci_lit.txt"),
            "--output",
            str(tmp_path / "out.pbtxt"),
            *flags,
        )
    assert "Give --created-date a UTC offset" in caplog.text
    assert "Pass --created-date" not in caplog.text


def test_cli_no_validate_writes_anyway(tmp_path):
    output = tmp_path / "out.pb"
    _run(
        "--input",
        str(SURF_DATA / "minisci_lit.txt"),
        "--output",
        str(output),
        "--no-validate",
    )
    assert len(datasets.load_dataset(output, as_dataset=True).reactions) == 9


def test_cli_missing_input(tmp_path, caplog):
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run("--input", str(tmp_path / "missing.tsv"))
    assert "Input file not found" in caplog.text


def test_cli_repeated_header(tmp_path, caplog):
    source = tmp_path / "bad.tsv"
    source.write_text("rxn_id\trxn_id\nr1\tr2\n")
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run("--input", str(source))
    assert "SURF header repeats columns: rxn_id" in caplog.text


# ---------------------------------------------------------------------------
# Agreement with convert_udm_to_ord on SURF's own UDM exports
# ---------------------------------------------------------------------------

_Role = reaction_pb2.ReactionRole.ReactionRoleType
# surf2udm.py writes amounts to four decimal places and yields to one; ORD stores
# float32, so the bound on each carries a little more than half the last place.
_UDM_AMOUNT_TOLERANCE = 6e-5
_UDM_YIELD_TOLERANCE = 0.05


def _amount(compound: reaction_pb2.Compound) -> tuple:
    """Returns a compound's amount kind, value, and units."""
    kind = compound.amount.WhichOneof("kind")
    if kind in ("moles", "volume"):
        quantity = getattr(compound.amount, kind)
        return kind, quantity.value, quantity.units
    return (kind,)


def _inputs(reaction: reaction_pb2.Reaction) -> list[tuple]:
    """Returns each input component's role, canonical SMILES, and amount, sorted."""
    return sorted(
        (
            _Role.Name(component.reaction_role),
            message_helpers.smiles_from_compound(component),
            _amount(component),
        )
        for reaction_input in reaction.inputs.values()
        for component in reaction_input.components
    )


def _products(reaction: reaction_pb2.Reaction) -> list[tuple]:
    """Returns each product's canonical SMILES and yields, sorted."""
    if not reaction.outcomes:
        return []
    return sorted(
        (
            message_helpers.smiles_from_compound(product),
            [
                m.percentage.value
                for m in product.measurements
                if m.type == reaction_pb2.ProductMeasurement.YIELD
            ],
        )
        for product in reaction.outcomes[0].products
    )


def _close(first: object, second: object, tolerance: float) -> bool:
    """Compares nested tuples and lists, allowing ``tolerance`` on floats."""
    if isinstance(first, float) and isinstance(second, float):
        return math.isclose(first, second, rel_tol=1e-6, abs_tol=tolerance)
    if isinstance(first, (list, tuple)) and isinstance(second, (list, tuple)):
        return len(first) == len(second) and all(
            _close(a, b, tolerance) for a, b in zip(first, second, strict=True)
        )
    return first == second


@pytest.mark.parametrize("stem", ["borylation_lit", "minisci_lit"])
def test_import_agrees_with_the_udm_converter(stem):
    direct = surf.read_surf(SURF_DATA / f"{stem}.txt", yields_as_fractions=True)
    via_udm = convert_udm_to_ord.convert(SURF_DATA / f"{stem}.xml")
    # surf2udm.py writes rxn_id as the REACTION ID with "_" replaced by "-".
    udm_ids = [
        element.attrib["ID"]
        for element in ET.parse(SURF_DATA / f"{stem}.xml").iter("REACTION")  # noqa: S314  (test data)
    ]
    by_id = {
        reaction.identifiers[0].value.replace("_", "-"): reaction
        for reaction in direct.reactions
    }
    assert sorted(udm_ids) == sorted(by_id)
    for udm_id, expected in zip(udm_ids, via_udm.reactions, strict=True):
        reaction = by_id[udm_id]
        assert _close(_inputs(reaction), _inputs(expected), _UDM_AMOUNT_TOLERANCE)
        assert _close(_products(reaction), _products(expected), _UDM_YIELD_TOLERANCE)
        assert reaction.conditions.temperature == expected.conditions.temperature
        assert reaction.outcomes[0].reaction_time == expected.outcomes[0].reaction_time
        assert reaction.notes == expected.notes
        assert reaction.provenance.doi == expected.provenance.doi
        # Some of SURF's UDM exports, such as minisci_lit.xml, have no ATMOSPHERE.
        atmosphere = expected.conditions.pressure.atmosphere
        if atmosphere.type:
            assert reaction.conditions.pressure.atmosphere == atmosphere
        # The UDM converter leaves product roles unset.
        for product in reaction.outcomes[0].products:
            assert product.reaction_role == _Role.PRODUCT

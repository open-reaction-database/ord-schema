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

"""Tests for convert_ord_to_udm, including round trips through convert_udm_to_ord."""

import collections
import logging
import pathlib
import xml.etree.ElementTree as ET
from unittest import mock

import pytest
from google.protobuf import text_format
from rdkit import Chem

import ord_schema
from ord_schema import datasets, message_helpers
from ord_schema.convert import surf
from ord_schema.convert.scripts import convert_ord_to_udm, convert_udm_to_ord
from ord_schema.proto import dataset_pb2, reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"
SAMPLE_UDM = TESTDATA / "sample_udm.xml"
SURF_DATA = TESTDATA / "surf"
SURF_STEMS = ("borylation_lit", "minisci_lit")


CATALYST_MOLBLOCK = Chem.MolToMolBlock(Chem.MolFromSmiles("c1ccccc1"))

RICH_REACTION = f"""
reaction_id: "ord-0123456789abcdef0123456789abcdef"
identifiers {{ type: REACTION_CXSMILES value: "CCO>>CC=O |$;;;$|" }}
identifiers {{ type: REACTION_SMILES value: "CCO>>CC=O" }}
identifiers {{ type: RINCHI value: "RInChI=1.00.1S/C2H6O/c1-2-3/h3H,2H2,1H3" }}
inputs {{
  key: "combined"
  value {{
    components {{
      identifiers {{ type: SMILES value: "CCO" }}
      identifiers {{ type: NAME value: "ethanol" }}
      amount {{ moles {{ value: 1.5 precision: 0.1 units: MILLIMOLE }} }}
      reaction_role: REACTANT
      is_limiting: true
    }}
    components {{
      identifiers {{ type: NAME value: "sodium hydride" }}
      identifiers {{ type: CAS_NUMBER value: "7646-69-7" }}
      amount {{ mass {{ value: 24 units: MILLIGRAM }} }}
      reaction_role: REAGENT
    }}
    components {{
      identifiers {{ type: MOLBLOCK value: {CATALYST_MOLBLOCK!r} details: "drawn" }}
      amount {{ unmeasured {{ type: CUSTOM details: "amount not reported in UDM" }} }}
      reaction_role: CATALYST
    }}
    components {{
      identifiers {{ type: IUPAC_NAME value: "oxolane" }}
      amount {{ volume {{ value: 10 units: MILLILITER }} }}
      reaction_role: SOLVENT
    }}
    components {{
      identifiers {{ type: SMILES value: "O" }}
      amount {{ volume {{ value: 5 units: MILLILITER }} }}
      reaction_role: WORKUP
    }}
    components {{
      identifiers {{ type: PUBCHEM_CID value: "123" }}
      amount {{ moles {{ value: 1 units: MILLIMOLE }} }}
      reaction_role: REAGENT
    }}
  }}
}}
setup {{ environment {{ type: GLOVE_BOX }} }}
conditions {{
  temperature {{ setpoint {{ value: 25 precision: 0.5 units: CELSIUS }} }}
  pressure {{
    setpoint {{ value: 1 units: BAR }}
    atmosphere {{ type: ARGON }}
  }}
  stirring {{ type: STIR_BAR rate {{ rpm: 600 }} }}
  reflux: false
  ph: 7
  conditions_are_dynamic: false
  details: "stirred overnight"
}}
notes {{ procedure_details: "Mix and stir." }}
observations {{ comment: "turned yellow" }}
outcomes {{
  reaction_time {{ value: 2 units: HOUR }}
  products {{
    identifiers {{ type: SMILES value: "CC=O" }}
    measurements {{ type: YIELD percentage {{ value: 85 precision: 2 }} }}
    reaction_role: PRODUCT
  }}
}}
outcomes {{ products {{ identifiers {{ type: NAME value: "acetaldehyde" }} }} }}
provenance {{
  experimenter {{
    name: "Ada Lovelace"
    email: "ada@example.com"
    organization: "Analytical Engines"
  }}
  record_created {{
    time {{ value: "2024-01-15" }}
    person {{ name: "Ada Lovelace" email: "ada@example.com" username: "ada" }}
  }}
  record_modified {{
    time {{ value: "2024-02-01T10:00:00" }}
    person {{ name: "Ada Lovelace" email: "ada@example.com" }}
  }}
  doi: "10.1000/xyz"
  patent: "US1234567B2"
  is_mined: false
}}
"""

# Everything in RICH_REACTION that the UDM file does not give back.
RICH_DROPPED = {
    "reaction_id",
    # The REACTION_CXSMILES has no UDM format, and UDM holds one RXNSTRUCTURE.
    "identifiers.type",
    "identifiers.value",
    # SMILES are written as MolBlocks; names and CAS numbers beside a structure,
    # the workup, and the PubChem-only reagent do not read back.
    "inputs.components.identifiers.type",
    "inputs.components.identifiers.value",
    "inputs.components.identifiers.details",
    "inputs.components.reaction_role",
    "inputs.components.is_limiting",
    "inputs.components.amount.moles.precision",
    "inputs.components.amount.moles.value",
    "inputs.components.amount.moles.units",
    "inputs.components.amount.mass.value",
    "inputs.components.amount.mass.units",
    "inputs.components.amount.volume.value",
    "inputs.components.amount.volume.units",
    "conditions.stirring.type",
    "conditions.details",
    "outcomes.products.identifiers.type",
    "outcomes.products.identifiers.value",
    "outcomes.products.reaction_role",
    "provenance.record_created.person.username",
    "provenance.record_modified.time.value",
}


def _rich_reaction() -> reaction_pb2.Reaction:
    """Returns a reaction that exercises most of the export."""
    return text_format.Parse(RICH_REACTION, reaction_pb2.Reaction())


def _convert_with_depositor(path: pathlib.Path) -> dataset_pb2.Dataset:
    """Reads a UDM file with depositor flags.

    sample_udm.xml has no SCIENTIST or CREATION_DATE; the flags fill the gaps.
    """
    return convert_udm_to_ord.convert(
        path,
        person_name="Test Scientist",
        email="test.scientist@example.com",
        created_date="2024-01-15",
    )


def _reimport(
    document: convert_ord_to_udm.UdmDocument,
    tmp_path: pathlib.Path,
    *,
    depositor: bool = False,
) -> dataset_pb2.Dataset:
    """Reads an exported document back with convert_udm_to_ord."""
    path = tmp_path / "export.xml"
    path.write_text(document.xml, encoding="utf-8")
    if depositor:
        return _convert_with_depositor(path)
    return convert_udm_to_ord.convert(path)


def _export_with_remaining(
    dataset: dataset_pb2.Dataset,
) -> tuple[convert_ord_to_udm.UdmDocument, list[reaction_pb2.Reaction]]:
    """Exports a dataset, also returning what each reaction left for the report."""
    remaining = []
    reaction_element = convert_ord_to_udm._reaction_element

    def spy(reaction, document):
        element = reaction_element(reaction, document)
        remaining.append(reaction)
        return element

    with mock.patch.object(convert_ord_to_udm, "_reaction_element", spy):
        document = convert_ord_to_udm.dataset_to_udm(dataset)
    return document, remaining


def _subtract(message: ord_schema.Message, remaining: ord_schema.Message) -> None:
    """Clears from ``message`` every scalar field still set in ``remaining``."""
    remaining_names = {field.name for field, _ in remaining.ListFields()}
    for field, value in message.ListFields():
        other = getattr(remaining, field.name)
        if field.message_type is None:
            if field.name in remaining_names:
                message.ClearField(field.name)
        elif field.message_type.GetOptions().map_entry:
            for key, item in value.items():
                if key in other:
                    _subtract(item, other[key])
        elif message_helpers.is_repeated(field):
            for item, other_item in zip(value, other, strict=True):
                _subtract(item, other_item)
        else:
            _subtract(value, other)


def _is_empty(message: ord_schema.Message) -> bool:
    """Returns whether a message sets no scalar field at any depth."""
    return not any(message_helpers.set_field_paths(message))


def _contains(expected: ord_schema.Message, actual: ord_schema.Message) -> bool:
    """Returns whether ``actual`` holds every scalar field ``expected`` sets.

    Repeated elements match distinct elements in any order, since import groups
    components by role. Map entries match any entry, since import merges inputs.
    """
    for field, value in expected.ListFields():
        other = getattr(actual, field.name)
        if field.message_type is None:
            if value != other:
                return False
        elif field.message_type.GetOptions().map_entry:
            for item in value.values():
                if not _is_empty(item) and not any(
                    _contains(item, candidate) for candidate in other.values()
                ):
                    return False
        elif message_helpers.is_repeated(field):
            available = list(other)
            for item in value:
                if _is_empty(item):
                    continue
                match = next(
                    (
                        index
                        for index, candidate in enumerate(available)
                        if _contains(item, candidate)
                    ),
                    None,
                )
                if match is None:
                    return False
                available.pop(match)
        elif not _contains(value, other):
            return False
    return True


def _assert_restores_what_it_claims(
    dataset: dataset_pb2.Dataset, tmp_path: pathlib.Path
) -> convert_ord_to_udm.UdmDocument:
    """Checks that every field the export cleared reads back with the same value."""
    document, remaining = _export_with_remaining(dataset)
    reimported = _reimport(document, tmp_path)
    assert len(reimported.reactions) == len(dataset.reactions)
    for original, left, actual in zip(
        dataset.reactions, remaining, reimported.reactions, strict=True
    ):
        claimed = reaction_pb2.Reaction()
        claimed.CopyFrom(original)
        _subtract(claimed, left)
        assert _contains(claimed, actual), f"{claimed}\nnot in\n{actual}"
    return document


def _variation(document: convert_ord_to_udm.UdmDocument, index: int = 0) -> ET.Element:
    """Returns the VARIATION of one exported reaction."""
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    variation = root.findall("REACTIONS/REACTION/VARIATION")[index]
    assert variation is not None
    return variation


# ---------------------------------------------------------------------------
# Round trips through convert_udm_to_ord
# ---------------------------------------------------------------------------


def test_sample_udm_round_trips(tmp_path):
    dataset = _convert_with_depositor(SAMPLE_UDM)
    document = convert_ord_to_udm.dataset_to_udm(dataset)
    assert _reimport(document, tmp_path, depositor=True) == dataset
    # The depositor flags fill record_created.person, which UDM has no place for.
    assert document.dropped == collections.Counter(
        {
            "provenance.record_created.person.name": 2,
            "provenance.record_created.person.email": 2,
        }
    )


@pytest.mark.parametrize("stem", SURF_STEMS)
def test_surf_udm_exports_round_trip(stem, tmp_path):
    dataset = convert_udm_to_ord.convert(SURF_DATA / f"{stem}.xml")
    document = convert_ord_to_udm.dataset_to_udm(dataset)
    assert _reimport(document, tmp_path) == dataset
    assert not document.dropped


@pytest.mark.parametrize("stem", SURF_STEMS)
def test_surf_tables_restore_what_they_claim(stem, tmp_path):
    dataset = surf.read_surf(SURF_DATA / f"{stem}.txt", yields_as_fractions=True)
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    # Every reaction has SMILES, which are written as MolBlocks.
    count = len(dataset.reactions)
    assert document.dropped["inputs.components.identifiers.type"] == count


def test_rich_reaction_restores_what_it_claims(tmp_path):
    dataset = dataset_pb2.Dataset(reactions=[_rich_reaction()])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    assert set(document.dropped) == RICH_DROPPED
    assert set(document.dropped.values()) == {1}


def test_rich_reaction_follows_schema_order():
    document = convert_ord_to_udm.dataset_to_udm(
        dataset_pb2.Dataset(reactions=[_rich_reaction()])
    )
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    assert [child.tag for child in root] == [
        "UDM_VERSION",
        "LEGAL",
        "CITATIONS",
        "MOLECULES",
        "REACTIONS",
    ]
    variation = _variation(document)
    assert [child.tag for child in variation] == [
        "CREATION_DATE",
        "MODIFICATION_DATE",
        "SCIENTIST",
        "REACTANT",
        "PRODUCT",
        "REAGENT",
        "CATALYST",
        "SOLVENT",
        "CONDITIONS",
        "COMMENT",
        "CITATION",
        "CITATION",
    ]
    group = variation.find("CONDITIONS/CONDITION_GROUP")
    assert group is not None
    assert [child.tag for child in group] == [
        "ATMOSPHERE",
        "PH",
        "PREPARATION",
        "PRESSURE",
        "REFLUX",
        "TEMPERATURE",
        "TIME",
        "STIRRING",
    ]


def test_rich_reaction_elements():
    document = convert_ord_to_udm.dataset_to_udm(
        dataset_pb2.Dataset(reactions=[_rich_reaction()])
    )
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    reaction = root.find("REACTIONS/REACTION")
    assert reaction is not None
    assert reaction.get("ID") == "ord-0123456789abcdef0123456789abcdef"
    structure = reaction.find("RXNSTRUCTURE")
    assert structure is not None
    assert (structure.get("format"), structure.text) == ("rsmiles", "CCO>>CC=O")
    variation = _variation(document)
    # A date and time is written as its date.
    assert variation.findtext("MODIFICATION_DATE") == "2024-02-01"
    temperature = variation.find("CONDITIONS/CONDITION_GROUP/TEMPERATURE")
    assert temperature is not None
    assert temperature.get("unit") == "degC"
    assert (temperature.findtext("min"), temperature.findtext("max")) == (
        "24.5",
        "25.5",
    )
    # UDM gives a reagent no SAMPLE_MASS.
    reagent = variation.find("REAGENT")
    assert reagent is not None
    assert [child.tag for child in reagent] == ["MOLECULE"]
    # The name and CAS number are written beside one another.
    molecule_id = reagent[0].get("MOL_ID")
    molecule = root.find(f"MOLECULES/MOLECULE[@ID='{molecule_id}']")
    assert molecule is not None
    assert molecule.findtext("NAME") == "sodium hydride"
    assert molecule.findtext("CAS") == "7646-69-7"
    assert root.findtext("LEGAL/PRODUCER") == "Analytical Engines"


# ---------------------------------------------------------------------------
# Vocabulary shared with convert_udm_to_ord
# ---------------------------------------------------------------------------


def test_unit_spellings_read_back():
    for message_type, spellings in convert_ord_to_udm._UNITS.items():
        message_descriptor = message_type.DESCRIPTOR
        assert message_descriptor is not None
        descriptor = message_descriptor.enum_types_by_name[
            f"{message_type.__name__}Unit"
        ]
        missing = {
            value.number
            for value in descriptor.values
            if value.name not in ("UNSPECIFIED", "KPSI")
        } - set(spellings)
        assert not missing, message_type.__name__
        for units, spelling in spellings.items():
            resolved = convert_udm_to_ord._resolve_unit(spelling.lower())
            assert resolved == (message_type, units), spelling


def test_condition_words_read_back():
    for atmosphere, word in convert_ord_to_udm._ATMOSPHERES.items():
        assert convert_udm_to_ord._ATMOSPHERE_TYPES[word] == atmosphere
    for environment, word in convert_ord_to_udm._ENVIRONMENTS.items():
        assert convert_udm_to_ord._ENVIRONMENT_TYPES[word] == environment
    assert (
        frozenset(convert_udm_to_ord._ENVIRONMENT_TYPES)
        == convert_ord_to_udm._ENVIRONMENT_KEYWORDS
    )


# ---------------------------------------------------------------------------
# Dataset fields
# ---------------------------------------------------------------------------


def _doi_reaction(doi: str) -> reaction_pb2.Reaction:
    """Returns a reaction with one named reactant and a DOI."""
    reaction = reaction_pb2.Reaction()
    component = reaction.inputs["combined"].components.add(
        reaction_role=reaction_pb2.ReactionRole.REACTANT
    )
    component.identifiers.add(type="NAME", value="benzene")
    reaction.provenance.doi = doi
    return reaction


def test_legal_doi_restores_the_description(tmp_path):
    dataset = dataset_pb2.Dataset(
        name="Screen",
        description="UDM dataset DOI: 10.1000/shared",
        reactions=[_doi_reaction("10.1000/shared"), _doi_reaction("10.1000/other")],
    )
    document = convert_ord_to_udm.dataset_to_udm(dataset)
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    assert root.findtext("LEGAL/DOI") == "10.1000/shared"
    assert root.findtext("LEGAL/TITLE") == "Screen"
    # LEGAL/DOI already gives the first reaction its DOI.
    assert [
        citation.findtext("DOI") for citation in root.findall("CITATIONS/CITATION")
    ] == ["10.1000/other"]
    reimported = _reimport(document, tmp_path)
    assert reimported.name == dataset.name
    assert reimported.description == dataset.description
    assert [reaction.provenance.doi for reaction in reimported.reactions] == [
        "10.1000/shared",
        "10.1000/other",
    ]


def test_legal_doi_needs_a_doi_on_every_reaction(caplog):
    dataset = dataset_pb2.Dataset(
        description="UDM dataset DOI: 10.1000/shared",
        reactions=[_doi_reaction("10.1000/shared"), _doi_reaction("")],
    )
    with caplog.at_level(logging.WARNING):
        document = convert_ord_to_udm.dataset_to_udm(dataset)
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    # Import would give the reaction without a DOI this one.
    assert root.find("LEGAL") is None
    assert "Dataset fields: description" in caplog.text


def test_unrestored_dataset_fields_are_named(caplog):
    dataset = dataset_pb2.Dataset(
        name="Screen",
        description="A screen",
        dataset_id="ord_dataset-0123456789abcdef0123456789abcdef",
        reactions=[_doi_reaction("10.1000/xyz")],
    )
    with caplog.at_level(logging.WARNING):
        convert_ord_to_udm.dataset_to_udm(dataset)
    assert "Dataset fields: description, dataset_id" in caplog.text


def test_reactions_to_udm_takes_a_title(tmp_path):
    document = convert_ord_to_udm.reactions_to_udm(
        [_doi_reaction("10.1000/xyz")], title=" Screen "
    )
    reimported = _reimport(document, tmp_path)
    assert reimported.name == "Screen"
    assert reimported.reactions[0].provenance.doi == "10.1000/xyz"


# ---------------------------------------------------------------------------
# Shared document state
# ---------------------------------------------------------------------------


def test_producer_is_written_only_when_shared():
    first, second = _doi_reaction("10.1000/a"), _doi_reaction("10.1000/b")
    first.provenance.experimenter.organization = "Lab A"
    second.provenance.experimenter.organization = "Lab B"
    document = convert_ord_to_udm.reactions_to_udm([first, second])
    assert "<PRODUCER>" not in document.xml
    assert document.dropped["provenance.experimenter.organization"] == 2


def test_molecules_and_citations_are_shared():
    document = convert_ord_to_udm.reactions_to_udm(
        [_doi_reaction("10.1000/xyz"), _doi_reaction("10.1000/xyz")]
    )
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    assert len(root.findall("MOLECULES/MOLECULE")) == 1
    assert len(root.findall("CITATIONS/CITATION")) == 1
    assert {
        element.get("CIT_ID")
        for element in root.findall("REACTIONS/REACTION/VARIATION/CITATION")
    } == {"c1"}


def test_reaction_ids_follow_the_udm_pattern():
    reactions = [
        reaction_pb2.Reaction(reaction_id="has spaces"),
        reaction_pb2.Reaction(reaction_id="reaction-1"),
        reaction_pb2.Reaction(reaction_id="reaction-1"),
        reaction_pb2.Reaction(),
    ]
    # UDM requires at least one MOLECULE.
    reactions[0].MergeFrom(_doi_reaction("10.1000/xyz"))
    document = convert_ord_to_udm.reactions_to_udm(reactions)
    root = ET.fromstring(document.xml)  # noqa: S314  (parses the exporter's own output)
    assert [element.get("ID") for element in root.iter("REACTION")] == [
        "reaction-1",
        "reaction-2",
        "reaction-3",
        "reaction-4",
    ]


# ---------------------------------------------------------------------------
# Single fields
# ---------------------------------------------------------------------------


def test_text_xml_cannot_hold_is_reported(tmp_path):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.notes.procedure_details = "stir\x00"
    document = convert_ord_to_udm.reactions_to_udm([reaction])
    assert "<PREPARATION>" not in document.xml
    assert document.dropped["notes.procedure_details"] == 1


def test_text_that_reads_back_different_is_reported(tmp_path):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.notes.procedure_details = "stir\r\n"
    reaction.observations.add(comment="  turned\r\nyellow  ")
    reaction.observations.add(comment="clear")
    reaction.provenance.patent = " US1234 "
    reaction.provenance.experimenter.name = "Ada "
    reaction.provenance.experimenter.organization = "ACME "
    reaction.provenance.record_created.time.value = "2024-01-15 "
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    assert document.dropped == collections.Counter(
        {
            "notes.procedure_details": 1,
            "observations.comment": 1,
            "provenance.patent": 1,
            "provenance.experimenter.name": 1,
            "provenance.experimenter.organization": 1,
            "provenance.record_created.time.value": 1,
        }
    )
    reimported = _reimport(document, tmp_path)
    # Surrounding whitespace is not kept, and a parser reads CRLF as LF.
    observations = reimported.reactions[0].observations
    assert [observation.comment for observation in observations] == [
        "turned\nyellow",
        "clear",
    ]


def test_procedure_that_reads_as_an_environment_is_reported():
    reaction = _doi_reaction("10.1000/xyz")
    reaction.notes.procedure_details = "Glovebox"
    document = convert_ord_to_udm.reactions_to_udm([reaction])
    assert "<PREPARATION>" not in document.xml
    assert document.dropped["notes.procedure_details"] == 1


@pytest.mark.parametrize(
    ("value", "written", "restored"),
    [
        ("2024-01-15", "2024-01-15", True),
        ("2024-01-15+05:00", "2024-01-15+05:00", True),
        ("2024-01-15 10:00:00", "2024-01-15", False),
        ("January 15, 2024", None, False),
        # Dates the calendar or xs:date does not have.
        ("2024-02-30", None, False),
        ("2024-02-30T10:00:00", None, False),
        ("0000-01-15", None, False),
        ("2024-01-15+15:00", None, False),
    ],
)
def test_creation_date(value, written, restored):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.provenance.record_created.time.value = value
    document = convert_ord_to_udm.reactions_to_udm([reaction])
    assert _variation(document).findtext("CREATION_DATE") == written
    assert ("provenance.record_created.time.value" not in document.dropped) == restored


@pytest.mark.parametrize(
    ("stirring", "dropped"),
    [
        ("type: CUSTOM details: '600 rpm' rate { rpm: 600 }", set()),
        (
            "type: STIR_BAR details: 'vigorous' rate { rpm: 600 type: HIGH }",
            {"type", "details", "rate.type"},
        ),
        ("type: STIR_BAR", {"type"}),
    ],
)
def test_stirring(stirring, dropped, tmp_path):
    reaction = _doi_reaction("10.1000/xyz")
    text_format.Parse(stirring, reaction.conditions.stirring)
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    assert {
        path.removeprefix("conditions.stirring.")
        for path in document.dropped
        if path.startswith("conditions.stirring.")
    } == dropped


def test_precision_that_does_not_read_back_is_reported(tmp_path):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.conditions.temperature.setpoint.CopyFrom(
        reaction_pb2.Temperature(value=1e30, precision=1e-30, units="KELVIN")
    )
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    assert document.dropped["conditions.temperature.setpoint.precision"] == 1
    temperature = _variation(document).find("CONDITIONS/CONDITION_GROUP/TEMPERATURE")
    assert temperature is not None
    assert temperature.find("exact") is not None


def test_amounts_are_positional_decimals(tmp_path):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.inputs["combined"].components[0].amount.moles.CopyFrom(
        reaction_pb2.Moles(value=1e-7, units="MOLE")
    )
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    assert _variation(document).findtext("REACTANT/AMOUNT") == "0.0000001"


def test_molblock_without_a_final_line_feed(tmp_path):
    reaction = reaction_pb2.Reaction()
    component = reaction.inputs["combined"].components.add(
        reaction_role=reaction_pb2.ReactionRole.SOLVENT
    )
    component.identifiers.add(type="MOLBLOCK", value=CATALYST_MOLBLOCK.rstrip())
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    # The type reads back; the value comes back with its line feed.
    assert dict(document.dropped) == {"inputs.components.identifiers.value": 1}


def test_rdfile_identifier_is_written_as_rxn(tmp_path):
    rxn_block = (TESTDATA / "esterification.rxn").read_text(encoding="utf-8")
    reaction = _doi_reaction("10.1000/xyz")
    reaction.identifiers.add(type="RDFILE", value=rxn_block)
    dataset = dataset_pb2.Dataset(reactions=[reaction])
    document = _assert_restores_what_it_claims(dataset, tmp_path)
    reimported = _reimport(document, tmp_path)
    identifier = reimported.reactions[0].identifiers[0]
    assert (identifier.type, identifier.details) == (
        reaction_pb2.ReactionIdentifier.CUSTOM,
        "rxn",
    )
    assert document.dropped["identifiers.type"] == 1


def test_compound_without_udm_identifiers_is_skipped():
    reaction = _doi_reaction("10.1000/xyz")
    component = reaction.inputs["combined"].components.add(
        reaction_role=reaction_pb2.ReactionRole.REAGENT
    )
    component.identifiers.add(type="CAS_NUMBER", value="not a CAS number")
    document = convert_ord_to_udm.reactions_to_udm([reaction])
    assert _variation(document).find("REAGENT") is None
    assert document.dropped["inputs.components.reaction_role"] == 1


def test_no_reactions_is_an_error():
    with pytest.raises(ValueError, match=r"^UDM requires at least one reaction$"):
        convert_ord_to_udm.dataset_to_udm(dataset_pb2.Dataset(name="empty"))


def test_no_molecules_is_an_error():
    reaction = reaction_pb2.Reaction()
    reaction.identifiers.add(type="REACTION_SMILES", value="CC>>CC")
    reaction.inputs["combined"].components.add(
        reaction_role=reaction_pb2.ReactionRole.WORKUP
    ).identifiers.add(type="NAME", value="water")
    with pytest.raises(ValueError, match=r"^UDM requires at least one MOLECULE"):
        convert_ord_to_udm.reactions_to_udm([reaction])


@pytest.mark.parametrize(
    ("keys", "reported"),
    [
        (("combined",), False),
        (("amine",), True),
        (("combined", "second"), True),
    ],
)
def test_input_grouping_is_reported(keys, reported):
    reaction = reaction_pb2.Reaction()
    for key in keys:
        reaction.inputs[key].components.add(
            reaction_role=reaction_pb2.ReactionRole.REACTANT
        ).identifiers.add(type="NAME", value=key)
    document = convert_ord_to_udm.reactions_to_udm([reaction])
    assert (convert_ord_to_udm.INPUT_GROUPING in document.dropped) is reported


def test_write_udm_keeps_the_previous_file_when_a_write_fails(tmp_path, monkeypatch):
    output = tmp_path / "dataset.xml"
    output.write_text("previous", encoding="utf-8")
    dataset = dataset_pb2.Dataset(reactions=[_doi_reaction("10.1000/xyz")])

    def write_part_then_fail(self, data, encoding=None, errors=None, newline=None):
        with self.open("w", encoding=encoding) as file:
            file.write(data[:10])
        raise OSError("disk full")

    monkeypatch.setattr(pathlib.Path, "write_text", write_part_then_fail)
    with pytest.raises(OSError, match=r"^disk full$"):
        convert_ord_to_udm.write_udm(dataset, output)
    assert output.read_text(encoding="utf-8") == "previous"
    assert list(tmp_path.iterdir()) == [output]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _run(*argv: str) -> None:
    """Runs the CLI."""
    convert_ord_to_udm.main(convert_ord_to_udm.parse_args(list(argv)))


def test_cli_writes_udm_and_reports_dropped_fields(tmp_path, caplog):
    reaction = _doi_reaction("10.1000/xyz")
    reaction.setup.vessel.type = reaction_pb2.Vessel.VIAL
    source = tmp_path / "dataset.pb.gz"
    datasets.save_dataset(dataset_pb2.Dataset(reactions=[reaction]), source)
    with caplog.at_level(logging.INFO):
        _run("--input", str(source))
    reimported = convert_udm_to_ord.convert(tmp_path / "dataset.xml")
    assert reimported.reactions[0].provenance.doi == "10.1000/xyz"
    assert "setup.vessel.type: 1 of 1 reaction(s)" in caplog.text


def test_cli_output_flag(tmp_path):
    source = tmp_path / "dataset.pbtxt"
    datasets.save_dataset(
        dataset_pb2.Dataset(reactions=[_doi_reaction("10.1000/xyz")]), source
    )
    _run("--input", str(source), "--output", str(tmp_path / "out.xml"))
    assert (tmp_path / "out.xml").is_file()


def test_cli_missing_input(tmp_path, caplog):
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit, match=r"^1$"):
        _run("--input", str(tmp_path / "missing.pb"))
    assert "Input file not found" in caplog.text

# Copyright 2025 Open Reaction Database Project Authors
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
"""Tests for convert_udm_to_ord."""

import pathlib
import textwrap
from unittest.mock import patch

import pytest

from ord_schema import datasets as ds_io
from ord_schema import validations
from ord_schema.convert.scripts import convert_udm_to_ord as conv
from ord_schema.proto import reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"
SAMPLE_UDM = TESTDATA / "sample_udm.xml"

# sample_udm.xml has no SCIENTIST / CREATION_DATE; CLI fills ORD-required gaps.
SAMPLE_DEPOSITOR = {
    "person_name": "Test Scientist",
    "email": "test.scientist@example.com",
    "created_date": "2024-01-15",
}


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def dataset():
    """Converts sample_udm.xml once and reuses the result across tests."""
    return conv.convert(
        SAMPLE_UDM,
        person_name=SAMPLE_DEPOSITOR["person_name"],
        email=SAMPLE_DEPOSITOR["email"],
        created_date=SAMPLE_DEPOSITOR["created_date"],
    )


# ---------------------------------------------------------------------------
# Basic structure
# ---------------------------------------------------------------------------


def test_basic_conversion_two_reactions(dataset):
    """One reaction with two variations → two ORD Reactions."""
    assert len(dataset.reactions) == 2


def test_dataset_name(dataset):
    assert dataset.name == "Test Dataset"


def test_dataset_description_contains_doi(dataset):
    assert "10.1000/test.doi" in dataset.description


def test_ids_are_left_for_submission(dataset):
    """reaction_id and dataset_id stay unset until ord-data submission."""
    assert dataset.dataset_id == ""
    for rxn in dataset.reactions:
        assert rxn.reaction_id == ""
        assert not any(
            "submission pipeline" in event.details
            for event in rxn.provenance.record_modified
        )


# ---------------------------------------------------------------------------
# Identifiers
# ---------------------------------------------------------------------------


def test_reaction_identifier_rsmiles(dataset):
    rxn = dataset.reactions[0]
    types = [i.type for i in rxn.identifiers]
    assert reaction_pb2.ReactionIdentifier.REACTION_SMILES in types


# ---------------------------------------------------------------------------
# Inputs and roles
# ---------------------------------------------------------------------------


def test_reactant_role(dataset):
    """The reactant compound must carry the REACTANT role."""
    rxn = dataset.reactions[0]
    roles = [
        c.reaction_role
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REACTANT
    ]
    assert len(roles) >= 1


def test_reagent_role(dataset):
    rxn = dataset.reactions[0]
    roles = [
        c.reaction_role
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REAGENT
    ]
    assert len(roles) >= 1


def test_catalyst_role(dataset):
    rxn = dataset.reactions[0]
    roles = [
        c.reaction_role
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.CATALYST
    ]
    assert len(roles) >= 1


def test_solvent_role(dataset):
    rxn = dataset.reactions[0]
    roles = [
        c.reaction_role
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.SOLVENT
    ]
    assert len(roles) >= 1


# ---------------------------------------------------------------------------
# Amount and units
# ---------------------------------------------------------------------------


def test_amount_units_mass_gram(dataset):
    """Reactant amount unit 'g' should map to GRAM."""
    rxn = dataset.reactions[0]
    reactant_components = [
        c
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REACTANT
    ]
    assert reactant_components
    comp = reactant_components[0]
    assert comp.amount.HasField("mass")
    assert comp.amount.mass.value == pytest.approx(1.5)
    assert comp.amount.mass.units == reaction_pb2.Mass.GRAM


@pytest.mark.parametrize(
    ("unit", "expected"),
    [
        ("mmol", reaction_pb2.Moles.MILLIMOLE),
        ("millimole", reaction_pb2.Moles.MILLIMOLE),
        ("micromole", reaction_pb2.Moles.MICROMOLE),
        ("nanomole", reaction_pb2.Moles.NANOMOLE),
    ],
)
def test_amount_units_moles_spellings(tmp_path, unit, expected):
    """UDM mol unit spellings should map to structured Moles amounts."""
    xml = textwrap.dedent(f"""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="M1"><NAME>A</NAME></MOLECULE>
            <MOLECULE ID="M2"><NAME>B</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION>
                <REAGENT>
                  <MOLECULE MOL_ID="M2"/>
                  <AMOUNT unit="{unit}">1.0</AMOUNT>
                </REAGENT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / f"moles_{unit}.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        person_name=SAMPLE_DEPOSITOR["person_name"],
        email=SAMPLE_DEPOSITOR["email"],
        created_date=SAMPLE_DEPOSITOR["created_date"],
    )
    by_role = {
        c.reaction_role: c for c in dataset.reactions[0].inputs["combined"].components
    }
    comp = by_role[reaction_pb2.ReactionRole.REAGENT]
    assert comp.amount.HasField("moles")
    assert comp.amount.moles.units == expected


def test_amount_units_moles_millimole(dataset):
    """Reagent amount unit 'mmol' should map to MILLIMOLE."""
    rxn = dataset.reactions[0]
    reagent_components = [
        c
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REAGENT
    ]
    assert reagent_components
    comp = reagent_components[0]
    assert comp.amount.HasField("moles")
    assert comp.amount.moles.units == reaction_pb2.Moles.MILLIMOLE


def test_amount_units_volume_milliliter(dataset):
    """Solvent amount unit 'ml' should map to MILLILITER."""
    rxn = dataset.reactions[0]
    solvent_components = [
        c
        for inp in rxn.inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.SOLVENT
    ]
    assert solvent_components
    comp = solvent_components[0]
    assert comp.amount.HasField("volume")
    assert comp.amount.volume.units == reaction_pb2.Volume.MILLILITER


def test_combined_amount_string_is_parsed(tmp_path):
    """SURF-style <AMOUNT>0.3000 mmol</AMOUNT> splits into value + unit."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT>0.3000 mmol</AMOUNT>
                </REACTANT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "combined_amount.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    reactant = next(
        c
        for inp in dataset.reactions[0].inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REACTANT
    )
    assert reactant.amount.moles.value == pytest.approx(0.3)
    assert reactant.amount.moles.units == reaction_pb2.Moles.MILLIMOLE


def test_missing_and_unsupported_amount_units_are_valid(tmp_path):
    """Unitless AMOUNT defaults to mol; unsupported units remain unmeasured."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="M1"><NAME>A</NAME></MOLECULE>
            <MOLECULE ID="M2"><NAME>B</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT>1.5</AMOUNT>
                </REACTANT>
                <REAGENT>
                  <MOLECULE MOL_ID="M2"/>
                  <AMOUNT unit="equiv">2</AMOUNT>
                </REAGENT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "amount_units.xml"
    p.write_text(xml)
    dataset = conv.convert(p)

    by_role = {
        c.reaction_role: c for c in dataset.reactions[0].inputs["combined"].components
    }
    unitless = by_role[reaction_pb2.ReactionRole.REACTANT].amount
    assert unitless.WhichOneof("kind") == "moles"
    assert unitless.moles.value == pytest.approx(1.5)
    assert unitless.moles.units == reaction_pb2.Moles.MOLE

    unsupported = by_role[reaction_pb2.ReactionRole.REAGENT].amount
    assert unsupported.WhichOneof("kind") == "unmeasured"
    assert unsupported.unmeasured.type == reaction_pb2.UnmeasuredAmount.CUSTOM
    assert "2" in unsupported.unmeasured.details
    assert "equiv" in unsupported.unmeasured.details
    validations.validate_message(unitless)
    validations.validate_message(unsupported)


def test_section_unwrap_maps_inputs_and_products(tmp_path):
    """SURF VARIATION/SECTION chemistry is promoted to variation level."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="M1"><NAME>Reactant</NAME></MOLECULE>
            <MOLECULE ID="M2"><NAME>Product</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION>
                <SECTION>
                  <CONDITIONS>
                    <TEMPERATURE><exact>60</exact></TEMPERATURE>
                    <TIME><exact>0.5</exact></TIME>
                  </CONDITIONS>
                  <REACTANT>
                    <MOLECULE MOL_ID="M1"/>
                    <AMOUNT>1.0 mmol</AMOUNT>
                  </REACTANT>
                  <PRODUCT>
                    <MOLECULE MOL_ID="M2"/>
                    <YIELD>13.0</YIELD>
                  </PRODUCT>
                </SECTION>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "section.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        email="a@b.com",
        person_name="A",
        created_date="2024-01-15",
    )
    rxn = dataset.reactions[0]
    assert len(rxn.inputs) == 1
    reactant = next(iter(rxn.inputs.values())).components[0]
    assert reactant.amount.moles.value == pytest.approx(1.0)
    assert rxn.conditions.temperature.setpoint.value == pytest.approx(60.0)
    assert rxn.conditions.temperature.setpoint.units == reaction_pb2.Temperature.CELSIUS
    assert len(rxn.outcomes) == 1
    assert rxn.outcomes[0].reaction_time.value == pytest.approx(0.5)
    assert rxn.outcomes[0].reaction_time.units == reaction_pb2.Time.HOUR
    product = rxn.outcomes[0].products[0]
    assert product.measurements[0].percentage.value == pytest.approx(13.0)


@pytest.mark.parametrize("in_section", [True, False])
def test_repeated_conditions_are_merged(tmp_path, in_section):
    """SURF writes PREPARATION in a second CONDITIONS; an empty one adds nothing."""
    chemistry = """
        <CONDITIONS>
          <TEMPERATURE><exact>120.00</exact></TEMPERATURE>
          <TIME><exact>48.0</exact></TIME>
          <ATMOSPHERE>ARGON</ATMOSPHERE>
        </CONDITIONS>
        <CONDITIONS>
          <PREPARATION>Prepared according to GP 1.</PREPARATION>
        </CONDITIONS>
        <CONDITIONS/>
        <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
    """
    if in_section:
        chemistry = f"<SECTION>{chemistry}</SECTION>"
    p = tmp_path / "repeated_conditions.xml"
    p.write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<UDM version="6.0.0">
  <LEGAL><TITLE>Test</TITLE></LEGAL>
  <MOLECULES><MOLECULE ID="M1"><NAME>Product</NAME></MOLECULE></MOLECULES>
  <REACTIONS>
    <REACTION ID="R1">
      <VARIATION>{chemistry}</VARIATION>
    </REACTION>
  </REACTIONS>
</UDM>
""")
    rxn = conv.convert(p).reactions[0]
    assert rxn.conditions.temperature.setpoint.value == pytest.approx(120.0)
    assert rxn.conditions.temperature.setpoint.units == reaction_pb2.Temperature.CELSIUS
    assert (
        rxn.conditions.pressure.atmosphere.type
        == reaction_pb2.PressureConditions.Atmosphere.ARGON
    )
    assert rxn.outcomes[0].reaction_time.value == pytest.approx(48.0)
    assert rxn.outcomes[0].reaction_time.units == reaction_pb2.Time.HOUR
    assert rxn.notes.procedure_details == "Prepared according to GP 1."
    assert not rxn.conditions.conditions_are_dynamic
    assert not rxn.conditions.details


# ---------------------------------------------------------------------------
# Conditions
# ---------------------------------------------------------------------------


def test_temperature_value(dataset):
    assert dataset.reactions[0].conditions.temperature.setpoint.value == pytest.approx(
        80.0
    )


def test_temperature_units(dataset):
    assert (
        dataset.reactions[0].conditions.temperature.setpoint.units
        == reaction_pb2.Temperature.CELSIUS
    )


def test_pressure_value(dataset):
    assert dataset.reactions[0].conditions.pressure.setpoint.value == pytest.approx(1.0)


def test_reflux(dataset):
    assert dataset.reactions[0].conditions.reflux is True


def test_ph(dataset):
    assert dataset.reactions[0].conditions.ph == pytest.approx(7.0)


def test_stirring_details(dataset):
    assert "600" in dataset.reactions[0].conditions.stirring.details


def test_stirring_type_inferred_from_details(dataset):
    """Structured UDM stirringRange has no method keyword; type is CUSTOM."""
    assert (
        dataset.reactions[0].conditions.stirring.type
        == reaction_pb2.StirringConditions.CUSTOM
    )


def test_stirring_rpm(dataset):
    assert dataset.reactions[0].conditions.stirring.rate.rpm == 600


def test_environment_fume_hood(dataset):
    env = dataset.reactions[0].setup.environment
    assert env.type == reaction_pb2.ReactionSetup.ReactionEnvironment.FUME_HOOD
    assert "benzaldehyde" in dataset.reactions[0].notes.procedure_details
    assert "fume hood" not in dataset.reactions[0].notes.procedure_details.lower()


# ---------------------------------------------------------------------------
# Outcomes
# ---------------------------------------------------------------------------


def test_reaction_time(dataset):
    rxn = dataset.reactions[0]
    assert rxn.outcomes[0].reaction_time.value == pytest.approx(2.0)
    assert rxn.outcomes[0].reaction_time.units == reaction_pb2.Time.HOUR


def test_yield_value(dataset):
    rxn = dataset.reactions[0]
    products = rxn.outcomes[0].products
    assert products
    measurements = [
        m
        for m in products[0].measurements
        if m.type == reaction_pb2.ProductMeasurement.YIELD
    ]
    assert measurements
    assert measurements[0].percentage.value == pytest.approx(85.0)


def test_second_variation_yield(dataset):
    rxn = dataset.reactions[1]
    products = rxn.outcomes[0].products
    assert products
    measurements = [
        m
        for m in products[0].measurements
        if m.type == reaction_pb2.ProductMeasurement.YIELD
    ]
    assert measurements
    assert measurements[0].percentage.value == pytest.approx(62.0)


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------


def test_provenance_doi(dataset):
    assert dataset.reactions[0].provenance.doi == "10.1000/test.doi"


def test_provenance_organization(dataset):
    assert dataset.reactions[0].provenance.experimenter.organization == "Test Lab"


def test_provenance_scientist(dataset):
    """Sample UDM has no SCIENTIST, so the CLI depositor is record_created only."""
    provenance = dataset.reactions[0].provenance
    assert provenance.experimenter.name == ""
    assert provenance.record_created.person.name == "Test Scientist"


def test_provenance_creation_date(dataset):
    assert "2024-01-15" in dataset.reactions[0].provenance.record_created.time.value


def test_is_not_mined(dataset):
    assert dataset.reactions[0].provenance.is_mined is False


def test_email_is_recorded_on_provenance(dataset):
    """CLI --email fills provenance when sample UDM has no SCIENTIST."""
    prov = dataset.reactions[0].provenance
    assert prov.record_created.person.email == "test.scientist@example.com"
    assert prov.experimenter.email == ""


def test_email_is_recorded_on_modification_records(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <SCIENTIST>
                  <NAME>Test Scientist</NAME>
                  <EMAIL>test@example.com</EMAIL>
                </SCIENTIST>
                <MODIFICATION_DATE>2024-03-01</MODIFICATION_DATE>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "moddate.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    prov = dataset.reactions[0].provenance
    modified = [e for e in prov.record_modified if "2024-03-01" in e.time.value]
    assert modified, "no record_modified event for the UDM modification date"
    assert modified[0].person.email == "test@example.com"


def test_plain_scientist_string_still_maps_name(tmp_path):
    """Legacy bare-name SCIENTIST strings keep working for the name field."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <SCIENTIST>Legacy Name</SCIENTIST>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "plain_scientist.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert dataset.reactions[0].provenance.experimenter.name == "Legacy Name"
    assert dataset.reactions[0].provenance.experimenter.email == ""


def test_repeated_scientist_maps_the_first(tmp_path, caplog):
    """SCIENTIST may repeat, and ORD has one experimenter: the first is used."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <SCIENTIST>
                  <NAME>Alice</NAME>
                  <EMAIL>alice@example.com</EMAIL>
                </SCIENTIST>
                <SCIENTIST><NAME>Bob</NAME></SCIENTIST>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "two_scientists.xml"
    p.write_text(xml)
    provenance = conv.convert(p).reactions[0].provenance
    assert provenance.experimenter.name == "Alice"
    assert provenance.experimenter.email == "alice@example.com"
    assert provenance.record_created.person.name == "Alice"
    assert provenance.record_created.person.email == "alice@example.com"
    assert "Multiple SCIENTIST elements" in caplog.text


def test_cli_person_flags_fill_missing_scientist(tmp_path):
    """CLI depositor flags populate provenance when UDM has no SCIENTIST."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "no_scientist.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        username="ada",
        person_name="Ada Lovelace",
        orcid="0000-0002-1825-0097",
        email="ada@example.com",
        created_date="2024-01-15",
    )
    person = dataset.reactions[0].provenance.record_created.person
    assert person.username == "ada"
    assert person.name == "Ada Lovelace"
    assert person.orcid == "0000-0002-1825-0097"
    assert person.email == "ada@example.com"
    assert "2024-01-15" in dataset.reactions[0].provenance.record_created.time.value
    experimenter = dataset.reactions[0].provenance.experimenter
    assert experimenter.username == ""
    assert experimenter.name == ""
    assert experimenter.orcid == ""
    assert experimenter.email == ""


def test_udm_creation_date_wins_over_cli(tmp_path):
    """UDM CREATION_DATE is preferred over --created-date."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <CREATION_DATE>2020-06-01</CREATION_DATE>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "creation_date.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p, created_date="2024-01-15", email="a@b.com", person_name="A"
    )
    assert "2020-06-01" in dataset.reactions[0].provenance.record_created.time.value


def test_validation_flag_hints_cover_common_gaps():
    """Validation failure text maps to the depositor CLI flags UDM often lacks."""
    email_hint = conv._validation_flag_hints(
        "User email is required for record_created"
    )
    assert "--email" in email_hint
    time_hint = conv._validation_flag_hints("RecordEvent must have `time` specified")
    assert "--created-date" in time_hint
    person_hint = conv._validation_flag_hints(
        "Person must have at least one of `username`, `name`, or `orcid` specified"
    )
    assert "--person-name" in person_hint
    assert conv._validation_flag_hints("unrelated error") == ""
    assert conv._validation_flag_hints("Invalid email address: bad@") == ""
    assert (
        conv._validation_flag_hints("Invalid ORCID: Enter as 0000-0000-0000-0000") == ""
    )
    assert (
        conv._validation_flag_hints(
            "Invalid email address: a@b.c\nDataset description is required"
        )
        == ""
    )


def test_udm_scientist_wins_over_cli_person_flags(tmp_path):
    """A UDM SCIENTIST is not mixed with the CLI depositor's username or ORCID."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <SCIENTIST>
                  <NAME>From UDM</NAME>
                  <EMAIL>udm@example.com</EMAIL>
                </SCIENTIST>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "udm_wins.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        person_name="From CLI",
        email="cli@example.com",
        username="cliuser",
        orcid="0000-0002-1825-0097",
    )
    person = dataset.reactions[0].provenance.record_created.person
    assert person.name == "From UDM"
    assert person.email == "udm@example.com"
    assert person.username == ""
    assert person.orcid == ""
    experimenter = dataset.reactions[0].provenance.experimenter
    assert experimenter.name == "From UDM"
    assert experimenter.email == "udm@example.com"
    assert experimenter.username == ""
    assert experimenter.orcid == ""


def test_cli_person_name_flag_is_distinct_from_dataset_name(tmp_path):
    """--person-name sets Person.name; --name still sets Dataset.name."""
    out = tmp_path / "out.pbtxt"
    args = conv.parse_args(
        [
            "--input",
            str(SAMPLE_UDM),
            "--output",
            str(out),
            "--name",
            "Dataset Title",
            "--person-name",
            "Person Display",
            "--no-validate",
        ]
    )
    assert args.name == "Dataset Title"
    assert args.person_name == "Person Display"
    conv.main(args)
    loaded = ds_io.load_dataset(out, as_dataset=True)
    assert loaded.name == "Dataset Title"


def test_sample_dataset_validates():
    """The sample UDM file converts to a dataset ORD validation accepts."""
    dataset = conv.convert(
        SAMPLE_UDM,
        person_name=SAMPLE_DEPOSITOR["person_name"],
        email=SAMPLE_DEPOSITOR["email"],
        created_date=SAMPLE_DEPOSITOR["created_date"],
    )
    validations.validate_datasets({"_COMBINED": dataset})


def test_structureless_molecule_gets_name_identifier(dataset):
    """A CUSTOM identifier would need a details string; NAME is the right type."""
    solvent = next(
        c
        for inp in dataset.reactions[0].inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.SOLVENT
    )
    assert [i.type for i in solvent.identifiers] == [
        reaction_pb2.CompoundIdentifier.NAME
    ]
    assert solvent.identifiers[0].value == "Ethanol"


def test_sample_reactant_has_molblock(dataset):
    """Realistic MOLSTRUCTURE in the sample becomes a MOLBLOCK identifier."""
    reactant = next(
        c
        for inp in dataset.reactions[0].inputs.values()
        for c in inp.components
        if c.reaction_role == reaction_pb2.ReactionRole.REACTANT
    )
    types = [i.type for i in reactant.identifiers]
    assert reaction_pb2.CompoundIdentifier.MOLBLOCK in types
    assert any("M  END" in i.value for i in reactant.identifiers)


# ---------------------------------------------------------------------------
# Both variations are independent reactions
# ---------------------------------------------------------------------------


def test_two_variations_independent(dataset):
    """Each variation produces a fully independent Reaction (not sharing state)."""
    r0, r1 = dataset.reactions[0], dataset.reactions[1]
    assert r0.conditions.temperature.setpoint.value == pytest.approx(80.0)
    assert r1.conditions.temperature.setpoint.value == pytest.approx(60.0)


# ---------------------------------------------------------------------------
# Robustness: missing / empty elements
# ---------------------------------------------------------------------------


def test_missing_molecules_does_not_crash(tmp_path):
    """A UDM file with no MOLECULES element should parse without crashing."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Empty</TITLE></LEGAL>
          <MOLECULES/>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1"/>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "empty.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert len(dataset.reactions) == 1


def test_unresolved_role_block_keeps_name_and_amount(tmp_path):
    """A role block missing from MOLECULES stays, with its name and amount."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>Known</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT unit="mmol">1</AMOUNT>
                </REACTANT>
                <REAGENT>
                  <MOLECULE MOL_ID="missing"/>
                  <NAME>Local reagent</NAME>
                  <AMOUNT unit="mmol">2</AMOUNT>
                </REAGENT>
                <CATALYST>
                  <MOLECULE MOL_ID="cat-only"/>
                </CATALYST>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "unresolved_role.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    components = dataset.reactions[0].inputs["combined"].components
    by_role = {c.reaction_role: c for c in components}
    reagent = by_role[reaction_pb2.ReactionRole.REAGENT]
    assert reagent.identifiers[0].value == "Local reagent"
    assert reagent.amount.moles.value == pytest.approx(2)
    catalyst = by_role[reaction_pb2.ReactionRole.CATALYST]
    assert catalyst.identifiers[0].value == "cat-only"
    assert catalyst.amount.WhichOneof("kind") == "unmeasured"


def test_variation_doi_wins_over_reaction_citation(tmp_path):
    """A resolved variation DOI is not replaced by a reaction-level citation."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE><DOI>10.1000/global</DOI></LEGAL>
          <CITATIONS>
            <CITATION ID="C1"><DOI>10.1000/variation</DOI></CITATION>
          </CITATIONS>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <CITATIONS>
                <CITATION>
                  <DOI>10.1000/reaction</DOI>
                  <PATENT_NUMBER>US1</PATENT_NUMBER>
                </CITATION>
              </CITATIONS>
              <VARIATION CIT_ID="C1">
                <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
            <REACTION ID="R2">
              <CITATIONS>
                <CITATION><DOI>10.1000/legacy</DOI></CITATION>
              </CITATIONS>
              <VARIATION>
                <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "doi_precedence.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    first, second = dataset.reactions
    assert first.provenance.doi == "10.1000/variation"
    assert first.provenance.patent == "US1"
    assert second.provenance.doi == "10.1000/legacy"


def test_variation_citations_supply_doi_and_patent(tmp_path):
    """VARIATION/CITATION supplies DOI and patent inline or through CIT_ID."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE><DOI>10.1000/global</DOI></LEGAL>
          <CITATIONS>
            <CITATION ID="C1"><PATENT_NUMBER>US123</PATENT_NUMBER></CITATION>
          </CITATIONS>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION CIT_ID="C1">
                <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
              </VARIATION>
            </REACTION>
            <REACTION ID="R2">
              <VARIATION>
                <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
                <CITATION/>
                <CITATION><DOI>10.1000/inline</DOI></CITATION>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "variation_citations.xml"
    p.write_text(xml)
    first, second = conv.convert(p).reactions
    assert first.provenance.patent == "US123"
    assert first.provenance.doi == "10.1000/global"
    assert second.provenance.doi == "10.1000/inline"
    assert not second.provenance.patent


def test_repeated_reaction_organisations_leave_city_unset(tmp_path):
    """Repeated ORGANISATION entries do not crash, and city stays unset.

    REACTION/ORGANISATIONS is not in the UDM 6.0.0 schema. The first
    reaction-level citation is still the patent fallback for older files.
    """
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1">
            <ORGANISATIONS>
              <ORGANISATION><ADDRESS>Boston</ADDRESS></ORGANISATION>
              <ORGANISATION><ADDRESS>Basel</ADDRESS></ORGANISATION>
            </ORGANISATIONS>
            <CITATIONS>
              <CITATION><PATENT_NUMBER>US1</PATENT_NUMBER></CITATION>
              <CITATION><PATENT_NUMBER>US2</PATENT_NUMBER></CITATION>
            </CITATIONS>
            <VARIATION><REACTANT><MOLECULE MOL_ID="M1"/></REACTANT></VARIATION>
          </REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "reaction_lists.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]
    assert reaction.provenance.city == ""
    assert reaction.provenance.patent == "US1"


def test_missing_reactions_exits(tmp_path, caplog):
    """A UDM file with no <REACTIONS> element should raise SystemExit."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>NoReactions</TITLE></LEGAL>
          <MOLECULES/>
        </UDM>
    """)
    p = tmp_path / "no_reactions.xml"
    p.write_text(xml)
    with pytest.raises(SystemExit, match=r"^1$"):
        conv.convert(p)
    assert "<REACTIONS> element not found" in caplog.text


def test_invalid_xml_exits(tmp_path, caplog):
    """A non-XML file should raise SystemExit."""
    p = tmp_path / "bad.xml"
    p.write_text("not xml at all <<<")
    with pytest.raises(SystemExit, match=r"^1$"):
        conv.convert(p)
    assert "Failed to parse XML" in caplog.text


def test_wrong_root_exits(tmp_path, caplog):
    """A well-formed XML file without <UDM> root should raise SystemExit."""
    xml = '<?xml version="1.0"?><ROOT/>'
    p = tmp_path / "wrong_root.xml"
    p.write_text(xml)
    with pytest.raises(SystemExit, match=r"^1$"):
        conv.convert(p)
    assert "<UDM> must be the root element" in caplog.text


def test_missing_file_exits(tmp_path, caplog):
    """A missing input path should raise SystemExit."""
    with pytest.raises(SystemExit, match=r"^1$"):
        conv.convert(tmp_path / "nonexistent.xml")
    assert "Input file not found" in caplog.text


# ---------------------------------------------------------------------------
# CLI round-trip
# ---------------------------------------------------------------------------


def test_cli_roundtrip(tmp_path):
    """CLI converts sample_udm.xml to .pbtxt and the file can be loaded back."""
    out = tmp_path / "out.pbtxt"
    args = conv.parse_args(
        ["--input", str(SAMPLE_UDM), "--output", str(out), "--no-validate"]
    )
    conv.main(args)
    assert out.exists()
    loaded = ds_io.load_dataset(out, as_dataset=True)
    assert len(loaded.reactions) == 2


def test_cli_name_override(tmp_path):
    """--name flag overrides the dataset name from the UDM file."""
    out = tmp_path / "out.pbtxt"
    args = conv.parse_args(
        [
            "--input",
            str(SAMPLE_UDM),
            "--output",
            str(out),
            "--name",
            "Custom Name",
            "--no-validate",
        ]
    )
    conv.main(args)
    loaded = ds_io.load_dataset(out, as_dataset=True)
    assert loaded.name == "Custom Name"


# ---------------------------------------------------------------------------
# AMOUNT with inline XML attribute
# ---------------------------------------------------------------------------


def test_amount_inline_unit_attribute(tmp_path):
    """<AMOUNT units="g">2.5</AMOUNT> must be parsed, not silently dropped."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="MOL-1"><NAME>Benzaldehyde</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="MOL-1"/>
                  <AMOUNT units="g">2.5</AMOUNT>
                </REACTANT>
                <PRODUCT>
                  <MOLECULE MOL_ID="MOL-1"/>
                </PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "inline.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    rxn = dataset.reactions[0]
    components = [c for inp in rxn.inputs.values() for c in inp.components]
    assert components, "no components found"
    comp = components[0]
    assert comp.amount.HasField("mass")
    assert comp.amount.mass.value == pytest.approx(2.5)
    assert comp.amount.mass.units == reaction_pb2.Mass.GRAM


# ---------------------------------------------------------------------------
# Multiple CONDITION_GROUPs
# ---------------------------------------------------------------------------


def test_multiple_condition_groups_does_not_crash(tmp_path):
    """Multiple CONDITION_GROUPs become one dynamic condition profile."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <TEMPERATURE units="c"><exact>80</exact></TEMPERATURE>
                  </CONDITION_GROUP>
                  <CONDITION_GROUP>
                    <TEMPERATURE units="c"><exact>100</exact></TEMPERATURE>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "multi_cg.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    conditions = dataset.reactions[0].conditions
    assert conditions.conditions_are_dynamic
    assert not conditions.temperature.HasField("setpoint")
    assert "Stage 1: temperature 80 c" in conditions.details
    assert "Stage 2: temperature 100 c" in conditions.details


def test_dynamic_condition_groups_preserve_stage_ranges(tmp_path):
    """Every min/max stage is retained without inventing a static setpoint."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
            <CONDITIONS>
              <CONDITION_GROUP>
                <TEMPERATURE><min>20</min><max>20</max></TEMPERATURE>
                <TIME><min>23</min><max>23</max></TIME>
              </CONDITION_GROUP>
              <CONDITION_GROUP>
                <TEMPERATURE><min>165</min><max>165</max></TEMPERATURE>
                <TIME><min>5</min><max>5</max></TIME>
              </CONDITION_GROUP>
              <CONDITION_GROUP><TIME><exact>6</exact></TIME></CONDITION_GROUP>
            </CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "dynamic_ranges.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert reaction.conditions.conditions_are_dynamic
    assert not reaction.conditions.temperature.HasField("setpoint")
    assert not reaction.outcomes[0].HasField("reaction_time")
    assert "Stage 1: temperature 20 degC; time 23 hr" in reaction.conditions.details
    assert "Stage 2: temperature 165 degC; time 5 hr" in reaction.conditions.details
    assert "Stage 3: time 6 hr" in reaction.conditions.details


def test_dynamic_condition_groups_map_preparation_once(tmp_path):
    """Stage PREPARATION sets the environment or notes, not stage details too."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <CONDITIONS>
              <CONDITION_GROUP>
                <PREPARATION>glove box</PREPARATION>
                <TEMPERATURE><exact>20</exact></TEMPERATURE>
              </CONDITION_GROUP>
              <CONDITION_GROUP>
                <PREPARATION>Then heat the mixture.</PREPARATION>
                <TEMPERATURE><exact>80</exact></TEMPERATURE>
              </CONDITION_GROUP>
            </CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "dynamic_preparation.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert (
        reaction.setup.environment.type
        == reaction_pb2.ReactionSetup.ReactionEnvironment.GLOVE_BOX
    )
    assert reaction.notes.procedure_details == "Then heat the mixture."
    assert "preparation" not in reaction.conditions.details
    assert "Stage 2: temperature 80 degC" in reaction.conditions.details


def test_later_stage_environment_stays_in_details(tmp_path):
    """A second environment keyword stays in that stage's details."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <CONDITIONS>
              <CONDITION_GROUP>
                <PREPARATION>glove box</PREPARATION>
                <TEMPERATURE><exact>20</exact></TEMPERATURE>
              </CONDITION_GROUP>
              <CONDITION_GROUP>
                <PREPARATION>fume hood</PREPARATION>
                <TEMPERATURE><exact>80</exact></TEMPERATURE>
              </CONDITION_GROUP>
            </CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "later_environment.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert (
        reaction.setup.environment.type
        == reaction_pb2.ReactionSetup.ReactionEnvironment.GLOVE_BOX
    )
    assert reaction.notes.procedure_details == ""
    assert "glove box" not in reaction.conditions.details
    assert "Stage 2: preparation fume hood; temperature 80 degC" in (
        reaction.conditions.details
    )


def test_second_environment_in_one_group_stays_in_details(tmp_path):
    """A second environment keyword in a single group stays in details."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <CONDITIONS>
              <CONDITION_GROUP>
                <PREPARATION>glove box</PREPARATION>
                <PREPARATION>fume hood</PREPARATION>
                <PREPARATION>Stir overnight.</PREPARATION>
                <TEMPERATURE><exact>20</exact></TEMPERATURE>
              </CONDITION_GROUP>
            </CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "second_environment.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert (
        reaction.setup.environment.type
        == reaction_pb2.ReactionSetup.ReactionEnvironment.GLOVE_BOX
    )
    assert reaction.notes.procedure_details == "Stir overnight."
    assert reaction.conditions.details == "preparation fume hood"


def test_conditions_level_environment_beside_condition_group(tmp_path):
    """CONDITIONS-level PREPARATION beside a CONDITION_GROUP sets the environment."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <CONDITIONS>
              <PREPARATION>fume hood</PREPARATION>
              <PREPARATION>glove box</PREPARATION>
              <CONDITION_GROUP>
                <TEMPERATURE><exact>20</exact></TEMPERATURE>
              </CONDITION_GROUP>
            </CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "conditions_level_environment.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert (
        reaction.setup.environment.type
        == reaction_pb2.ReactionSetup.ReactionEnvironment.FUME_HOOD
    )
    assert reaction.notes.procedure_details == ""
    assert reaction.conditions.details == "preparation glove box"


def test_condition_ranges_and_unmapped_fields_are_preserved(tmp_path):
    """Ranges map structurally while unsupported condition fields remain as text."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <PRODUCT>
              <MOLECULE MOL_ID="M1"/>
              <YIELD><min>80</min><max>90</max></YIELD>
            </PRODUCT>
            <CONDITIONS><CONDITION_GROUP>
              <TEMPERATURE>
                <min>20</min><max>30</max>
                <incr unit="degC/hour">5</incr>
              </TEMPERATURE>
              <STIRRING><min>490</min><max>510</max></STIRRING>
              <BUFFER_TYPE>phosphate</BUFFER_TYPE>
              <BUFFER_CONCENTRATION><exact>0.1</exact></BUFFER_CONCENTRATION>
              <REACTION_MOLARITY><exact>0.5</exact></REACTION_MOLARITY>
              <TOTAL_VOLUME><exact>10</exact></TOTAL_VOLUME>
              <REAGENT_ID>R1</REAGENT_ID>
            </CONDITION_GROUP></CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "condition_ranges.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert reaction.conditions.temperature.setpoint.value == pytest.approx(25)
    assert reaction.conditions.temperature.setpoint.precision == pytest.approx(5)
    assert reaction.conditions.stirring.rate.rpm == 500
    measurement = reaction.outcomes[0].products[0].measurements[0]
    assert measurement.percentage.value == pytest.approx(85)
    assert measurement.percentage.precision == pytest.approx(5)
    details = reaction.conditions.details
    assert "ramp=5 degc/hour" in details
    assert "stirring 500±10 rpm" in details
    assert "buffer type phosphate" in details
    assert "buffer concentration 0.1 mol/L" in details
    assert "reaction molarity 0.5 mol/L" in details
    assert "total volume 10 L" in details
    assert "reagent id R1" in details


def test_lone_and_inverted_condition_bounds(tmp_path):
    """Lone bounds remain text; inverted complete ranges stay valid."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
            <CONDITIONS><CONDITION_GROUP>
              <TEMPERATURE><max>100</max></TEMPERATURE>
              <PRESSURE unit="bar"><min>2</min><max>1</max></PRESSURE>
              <BUFFER_CONCENTRATION><min unit="mol/L">0.1</min></BUFFER_CONCENTRATION>
            </CONDITION_GROUP></CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "condition_bounds.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]

    assert not reaction.conditions.temperature.HasField("setpoint")
    assert "temperature <=100 degC" in reaction.conditions.details
    assert reaction.conditions.pressure.setpoint.value == pytest.approx(1.5)
    assert reaction.conditions.pressure.setpoint.precision == pytest.approx(0.5)
    assert "buffer concentration >=0.1 mol/L" in reaction.conditions.details
    validations.validate_message(reaction.conditions)


# ---------------------------------------------------------------------------
# Unsafe filename sanitisation
# ---------------------------------------------------------------------------


def test_safe_filename_strips_path_separators():
    assert conv._safe_filename("Pd/C Hydrogenation") == "Pd_C Hydrogenation"


def test_safe_filename_traversal():
    result = conv._safe_filename("../../etc/cron.d/exploit")
    assert "/" not in result
    assert "\\" not in result


def test_safe_filename_special_chars():
    result = conv._safe_filename("Reaction: A → B")
    assert ":" not in result


def test_cli_title_with_slash_does_not_escape(tmp_path, monkeypatch):
    """Dataset name with '/' must not create a subdirectory."""
    monkeypatch.chdir(tmp_path)
    args = conv.parse_args(
        ["--input", str(SAMPLE_UDM), "--name", "A/B", "--no-validate"]
    )
    conv.main(args)
    assert (tmp_path / "A_B.pbtxt").exists()
    assert not (tmp_path / "A").is_dir()


# ---------------------------------------------------------------------------
# Modification date as plain string
# ---------------------------------------------------------------------------


def test_modification_date_string_is_preserved(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <MODIFICATION_DATE>2024-03-01</MODIFICATION_DATE>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "moddate.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    prov = dataset.reactions[0].provenance
    assert any("2024-03-01" in e.time.value for e in prov.record_modified)


# ---------------------------------------------------------------------------
# No empty outcome for input-only variations
# ---------------------------------------------------------------------------


def test_no_outcome_when_no_products_or_duration(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT>1.0</AMOUNT>
                  <AMOUNT_UNIT>g</AMOUNT_UNIT>
                </REACTANT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "no_outcome.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert len(dataset.reactions[0].outcomes) == 0


# ---------------------------------------------------------------------------
# Input grouping: one ReactionInput per variation
# ---------------------------------------------------------------------------


def test_components_without_addition_order_share_one_input(tmp_path):
    """Role blocks with no addition info share one ReactionInput."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="m1"><NAME>Reactant A</NAME></MOLECULE>
            <MOLECULE ID="m2"><NAME>Reagent B</NAME></MOLECULE>
            <MOLECULE ID="m3"><NAME>Catalyst C</NAME></MOLECULE>
            <MOLECULE ID="m4"><NAME>Solvent D</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="m1"/>
                  <AMOUNT unit="mmol">1.5</AMOUNT>
                </REACTANT>
                <REAGENT>
                  <MOLECULE MOL_ID="m2"/>
                  <AMOUNT unit="mmol">2.0</AMOUNT>
                </REAGENT>
                <CATALYST>
                  <MOLECULE MOL_ID="m3"/>
                  <AMOUNT unit="mmol">0.05</AMOUNT>
                </CATALYST>
                <SOLVENT>
                  <MOLECULE MOL_ID="m4"/>
                  <VOLUME unit="mL">5</VOLUME>
                </SOLVENT>
                <PRODUCT><MOLECULE MOL_ID="m1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "input_grouping.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p, email="a@b.com", person_name="A", created_date="2024-01-15"
    )
    rxn = dataset.reactions[0]

    assert list(rxn.inputs) == ["combined"]
    components = rxn.inputs["combined"].components
    assert len(components) == 4

    by_role = {c.reaction_role: c for c in components}
    reactant = by_role[reaction_pb2.ReactionRole.REACTANT]
    assert reactant.identifiers[0].value == "Reactant A"
    assert reactant.amount.moles.value == pytest.approx(1.5)
    assert reactant.amount.moles.units == reaction_pb2.Moles.MILLIMOLE

    reagent = by_role[reaction_pb2.ReactionRole.REAGENT]
    assert reagent.identifiers[0].value == "Reagent B"
    assert reagent.amount.moles.value == pytest.approx(2.0)
    assert reagent.amount.moles.units == reaction_pb2.Moles.MILLIMOLE

    catalyst = by_role[reaction_pb2.ReactionRole.CATALYST]
    assert catalyst.identifiers[0].value == "Catalyst C"
    assert catalyst.amount.moles.value == pytest.approx(0.05)
    assert catalyst.amount.moles.units == reaction_pb2.Moles.MILLIMOLE

    solvent = by_role[reaction_pb2.ReactionRole.SOLVENT]
    assert solvent.identifiers[0].value == "Solvent D"
    assert solvent.amount.volume.value == pytest.approx(5.0)
    assert solvent.amount.volume.units == reaction_pb2.Volume.MILLILITER
    assert not solvent.amount.HasField("volume_includes_solutes")


def test_same_mol_in_two_roles_stays_two_components(tmp_path):
    """Same molecule in two roles stays two components of one input."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="MOL-W"><NAME>Water</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="MOL-W"/>
                  <AMOUNT>1.0</AMOUNT><AMOUNT_UNIT>g</AMOUNT_UNIT>
                </REACTANT>
                <SOLVENT>
                  <MOLECULE MOL_ID="MOL-W"/>
                  <AMOUNT>10</AMOUNT><AMOUNT_UNIT>ml</AMOUNT_UNIT>
                </SOLVENT>
                <PRODUCT>
                  <MOLECULE MOL_ID="MOL-W"/>
                </PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "dual_role.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    rxn = dataset.reactions[0]
    assert list(rxn.inputs) == ["combined"]
    components = rxn.inputs["combined"].components
    assert len(components) == 2
    by_role = {c.reaction_role: c for c in components}
    reactant = by_role[reaction_pb2.ReactionRole.REACTANT]
    solvent = by_role[reaction_pb2.ReactionRole.SOLVENT]
    assert reactant.amount.mass.value == pytest.approx(1.0)
    assert reactant.amount.mass.units == reaction_pb2.Mass.GRAM
    assert solvent.amount.volume.value == pytest.approx(10)
    assert solvent.amount.volume.units == reaction_pb2.Volume.MILLILITER


# ---------------------------------------------------------------------------
# Non-finite float values dropped
# ---------------------------------------------------------------------------


def test_infinite_amount_is_dropped(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT>1e999</AMOUNT>
                  <AMOUNT_UNIT>g</AMOUNT_UNIT>
                </REACTANT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "inf_amount.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    all_comps = [
        c for inp in dataset.reactions[0].inputs.values() for c in inp.components
    ]
    comp = next(iter(all_comps))
    assert not comp.amount.HasField("mass")
    assert not comp.amount.HasField("moles")
    assert not comp.amount.HasField("volume")


def test_invalid_temperature_and_time_are_skipped(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <AMOUNT unit="g">1</AMOUNT>
                </REACTANT>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <TEMPERATURE units="c"><exact>nan</exact></TEMPERATURE>
                    <TIME units="min"><exact>not-a-number</exact></TIME>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "invalid_conditions.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        description="Invalid conditions regression test",
        email="test@example.com",
        person_name="Test Scientist",
        created_date="2024-01-15",
    )
    reaction = dataset.reactions[0]
    assert not reaction.conditions.temperature.HasField("setpoint")
    assert not reaction.outcomes[0].HasField("reaction_time")
    validations.validate_datasets({"_COMBINED": dataset})


# ---------------------------------------------------------------------------
# MOLSTRUCTURE with format attribute
# ---------------------------------------------------------------------------


_BENZALDEHYDE_MOLBLOCK = """
     RDKit          2D

  8  8  0  0  0  0  0  0  0  0999 V2000
   -3.0851    0.4695    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -2.0677   -0.6327    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6045   -0.3028    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1586    1.1294    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3047    1.4594    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.3221    0.3572    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.8762   -1.0750    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.4129   -1.4050    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  1  0
  3  4  2  0
  4  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  2  0
  8  3  1  0
M  END
"""


def _udm_with_molstructure(molstructure: str) -> str:
    """Builds a one-variation UDM file whose molecule carries ``molstructure``."""
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<UDM version="6.0.0">
  <LEGAL><TITLE>Test</TITLE></LEGAL>
  <MOLECULES>
    <MOLECULE ID="M1">
      <NAME>Benzaldehyde</NAME>
      <MOLSTRUCTURE format="mol">{molstructure}</MOLSTRUCTURE>
    </MOLECULE>
  </MOLECULES>
  <REACTIONS>
    <REACTION ID="R1">
      <VARIATION ID="V1">
        <REACTANT>
          <MOLECULE MOL_ID="M1"/>
          <AMOUNT>1.0</AMOUNT><AMOUNT_UNIT>g</AMOUNT_UNIT>
        </REACTANT>
        <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
      </VARIATION>
    </REACTION>
  </REACTIONS>
</UDM>
"""


def _first_component(dataset):
    """Returns the first input component of the first reaction."""
    return next(
        c for inp in dataset.reactions[0].inputs.values() for c in inp.components
    )


def test_molstructure_with_format_attribute(tmp_path):
    """A readable MolBlock becomes a MOLBLOCK identifier, attributes notwithstanding."""
    p = tmp_path / "molblock_attr.xml"
    p.write_text(_udm_with_molstructure(_BENZALDEHYDE_MOLBLOCK))
    comp = _first_component(conv.convert(p))
    molblock_ids = [
        i
        for i in comp.identifiers
        if i.type == reaction_pb2.CompoundIdentifier.MOLBLOCK
    ]
    assert molblock_ids, "no MOLBLOCK identifier found"
    assert "M  END" in molblock_ids[0].value
    assert "{" not in molblock_ids[0].value, "dict repr leaked into identifier value"


def test_indented_molstructure_is_recovered(tmp_path):
    """A MolBlock indented by an XML formatter is dedented back into shape."""
    indented = textwrap.indent(_BENZALDEHYDE_MOLBLOCK, "    ")
    p = tmp_path / "molblock_indented.xml"
    p.write_text(_udm_with_molstructure(indented))
    comp = _first_component(conv.convert(p))
    molblock_ids = [
        i
        for i in comp.identifiers
        if i.type == reaction_pb2.CompoundIdentifier.MOLBLOCK
    ]
    assert molblock_ids, "indented MolBlock was not recovered"
    assert conv._molblock_parses(molblock_ids[0].value)


def test_unreadable_molstructure_falls_back_to_name(tmp_path):
    """An unreadable MOLSTRUCTURE must not be recorded as a MOLBLOCK; ORD rejects it."""
    p = tmp_path / "molblock_bad.xml"
    p.write_text(_udm_with_molstructure("molblock content here"))
    comp = _first_component(conv.convert(p))
    types = [i.type for i in comp.identifiers]
    assert reaction_pb2.CompoundIdentifier.MOLBLOCK not in types
    assert types == [reaction_pb2.CompoundIdentifier.NAME]
    assert comp.identifiers[0].value == "Benzaldehyde"


_SMILES_MOLSTRUCTURE = '<MOLSTRUCTURE format="smiles">O=Cc1ccccc1</MOLSTRUCTURE>'


@pytest.mark.parametrize(
    ("before", "molfile_format"),
    [
        (_SMILES_MOLSTRUCTURE, 'format="molfile"'),
        (_SMILES_MOLSTRUCTURE, 'format="mol"'),
        (_SMILES_MOLSTRUCTURE, ""),
        ('<MOLSTRUCTURE format="molfile"/>', 'format="molfile"'),
    ],
)
def test_repeated_molstructure_uses_the_molfile(tmp_path, before, molfile_format):
    """MOLSTRUCTURE repeats once per format; the first non-empty molfile is used."""
    p = tmp_path / "molblock_repeated.xml"
    p.write_text(
        _udm_with_molstructure(_BENZALDEHYDE_MOLBLOCK).replace(
            '<MOLSTRUCTURE format="mol">', f"{before}<MOLSTRUCTURE {molfile_format}>"
        )
    )
    comp = _first_component(conv.convert(p))
    assert [i.type for i in comp.identifiers] == [
        reaction_pb2.CompoundIdentifier.MOLBLOCK
    ]
    assert conv._molblock_parses(comp.identifiers[0].value)


def test_repeated_molstructure_without_molfile_falls_back_to_name(tmp_path, caplog):
    """A MOLSTRUCTURE repeated only in other formats leaves the molecule's NAME."""
    p = tmp_path / "molblock_repeated_no_molfile.xml"
    p.write_text(
        _udm_with_molstructure("O=Cc1ccccc1")
        .replace('format="mol"', 'format="smiles"')
        .replace(
            "<NAME>Benzaldehyde</NAME>",
            "<NAME>Benzaldehyde</NAME>"
            '<MOLSTRUCTURE format="inchi">'
            "InChI=1S/C7H6O/c8-6-7-4-2-1-3-5-7/h1-6H</MOLSTRUCTURE>",
        )
    )
    comp = _first_component(conv.convert(p))
    assert [i.type for i in comp.identifiers] == [reaction_pb2.CompoundIdentifier.NAME]
    assert comp.identifiers[0].value == "Benzaldehyde"
    assert "has no molfile entry" in caplog.text


# ---------------------------------------------------------------------------
# ValidationError exits cleanly
# ---------------------------------------------------------------------------


def test_validation_errors_exit_cleanly(tmp_path):
    """validate_datasets raising ValidationError must cause sys.exit(1)."""
    out = tmp_path / "out.pbtxt"
    args = conv.parse_args(["--input", str(SAMPLE_UDM), "--output", str(out)])
    with (
        patch(
            "ord_schema.convert.scripts.convert_udm_to_ord.validations.validate_datasets",
            side_effect=validations.ValidationError("forced error"),
        ),
        pytest.raises(SystemExit, match=r"^1$") as exc_info,
    ):
        conv.main(args)
    assert exc_info.value.code == 1
    assert not out.exists()


def test_no_validate_writes_despite_mock_error(tmp_path):
    """--no-validate skips validation entirely; file is written regardless."""
    out = tmp_path / "out.pbtxt"
    args = conv.parse_args(
        ["--input", str(SAMPLE_UDM), "--output", str(out), "--no-validate"]
    )
    with patch(
        "ord_schema.convert.scripts.convert_udm_to_ord.validations.validate_datasets",
        side_effect=validations.ValidationError("forced error"),
    ):
        conv.main(args)  # must NOT raise — validation is skipped
    assert out.exists()


# ---------------------------------------------------------------------------
# Empty <REACTIONS/> element
# ---------------------------------------------------------------------------


def test_empty_reactions_element_does_not_crash(tmp_path):
    """<REACTIONS/> (self-closing) must not raise AttributeError."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Empty</TITLE></LEGAL>
          <MOLECULES/>
          <REACTIONS/>
        </UDM>
    """)
    p = tmp_path / "empty_reactions.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert len(dataset.reactions) == 0


# ---------------------------------------------------------------------------
# Text elements with XML attributes
# ---------------------------------------------------------------------------


def test_producer_with_attribute_does_not_crash(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL>
            <TITLE>Test</TITLE>
            <PRODUCER id="P1">Test Lab</PRODUCER>
          </LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "producer_attr.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert dataset.reactions[0].provenance.experimenter.organization == "Test Lab"


def test_name_with_attribute_does_not_crash(tmp_path):
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="M1">
              <NAME lang="en">Benzaldehyde</NAME>
            </MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "name_attr.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    rxn = dataset.reactions[0]
    product_ids = [i.value for p in rxn.outcomes[0].products for i in p.identifiers]
    assert any("Benzaldehyde" in v for v in product_ids)


# ---------------------------------------------------------------------------
# <PH>7.0</PH> plain string
# ---------------------------------------------------------------------------


def test_ph_plain_string_is_parsed(tmp_path):
    """<PH>7.0</PH> (no <exact> child) must be parsed, not silently dropped."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION ID="V1">
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <PH>7.0</PH>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "ph_plain.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert dataset.reactions[0].conditions.ph == pytest.approx(7.0)


# ---------------------------------------------------------------------------
# Reaxys-style incomplete UDM policies
# ---------------------------------------------------------------------------


def test_reaction_product_id_creates_outcome(tmp_path):
    """REACTION/PRODUCT_ID fills outcomes when VARIATION has no PRODUCT block."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="969129"><NAME>product-a</NAME></MOLECULE>
            <MOLECULE ID="R1"><NAME>reagent</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="RXN">
              <PRODUCT_ID>969129</PRODUCT_ID>
              <VARIATION>
                <REAGENT><MOLECULE MOL_ID="R1"/></REAGENT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "product_id.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert len(dataset.reactions[0].outcomes) == 1
    assert dataset.reactions[0].outcomes[0].products[0].identifiers[0].value == (
        "product-a"
    )


def test_missing_amount_becomes_unmeasured_custom(tmp_path):
    """Inputs without AMOUNT get UnmeasuredAmount CUSTOM (ORD requires an amount)."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>water</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <REAGENT><MOLECULE MOL_ID="M1"/></REAGENT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "no_amount.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    reagent = next(iter(dataset.reactions[0].inputs.values())).components[0]
    assert reagent.amount.WhichOneof("kind") == "unmeasured"
    assert reagent.amount.unmeasured.type == reaction_pb2.UnmeasuredAmount.CUSTOM
    assert "not reported" in reagent.amount.unmeasured.details


def test_pressure_without_unit_is_not_setpoint(tmp_path):
    """Unitless PRESSURE is not written to setpoint; raw value goes to details."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <REAGENT><MOLECULE MOL_ID="M1"/></REAGENT>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <PRESSURE><exact>760.051</exact></PRESSURE>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "unitless_pressure.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    pressure = dataset.reactions[0].conditions.pressure
    assert not pressure.setpoint.HasField("value")
    assert "pressure 760.051" in dataset.reactions[0].conditions.details


def test_pressure_range_without_unit_keeps_bounds(tmp_path):
    """A unitless pressure range stays in details as midpoint and width."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS><REACTION ID="R1"><VARIATION>
            <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
            <CONDITIONS><CONDITION_GROUP>
              <PRESSURE><min>1</min><max>3</max></PRESSURE>
            </CONDITION_GROUP></CONDITIONS>
          </VARIATION></REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "unitless_pressure_range.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]
    assert not reaction.conditions.pressure.setpoint.HasField("value")
    assert "pressure 2±1" in reaction.conditions.details


def test_empty_molecule_name_falls_back_to_mol_id(tmp_path):
    """Structureless empty-NAME molecules use the mol ID as NAME identifier."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="28870379"><NAME/></MOLECULE>
            <MOLECULE ID="P1"><NAME>product</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>P1</PRODUCT_ID>
              <VARIATION>
                <REAGENT>
                  <MOLECULE MOL_ID="28870379"/>
                  <NAME/>
                </REAGENT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "empty_name.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    reagent = dataset.reactions[0].inputs["combined"].components[0]
    assert reagent.identifiers[0].type == reaction_pb2.CompoundIdentifier.NAME
    assert reagent.identifiers[0].value == "28870379"


def test_reaction_reactant_id_creates_inputs(tmp_path):
    """REACTION/REACTANT_ID fills inputs when VARIATION has no role compounds."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="1209228"><NAME>reactant-a</NAME></MOLECULE>
            <MOLECULE ID="P1"><NAME>product</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS>
            <REACTION ID="RXN">
              <REACTANT_ID>1209228</REACTANT_ID>
              <PRODUCT_ID>P1</PRODUCT_ID>
              <VARIATION>
                <CITATION CIT_ID="1"/>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "reactant_id.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    assert "REACTANT_IDS" in dataset.reactions[0].inputs
    reactant = dataset.reactions[0].inputs["REACTANT_IDS"].components[0]
    assert reactant.reaction_role == reaction_pb2.ReactionRole.REACTANT
    assert reactant.identifiers[0].value == "reactant-a"
    assert reactant.amount.WhichOneof("kind") == "unmeasured"


def test_reagent_block_keeps_referenced_reactants(tmp_path):
    """A REAGENT block does not drop reactants supplied only as REACTANT_ID."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="R1"><NAME>reactant-a</NAME></MOLECULE>
            <MOLECULE ID="S1"><NAME>solvent-a</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS><REACTION ID="R1">
            <REACTANT_ID>R1</REACTANT_ID>
            <VARIATION>
              <REAGENT><MOLECULE MOL_ID="S1"/></REAGENT>
            </VARIATION>
          </REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "reagent_and_reactant_id.xml"
    p.write_text(xml)
    components = conv.convert(p).reactions[0].inputs["combined"].components
    by_role = {c.reaction_role: c for c in components}
    assert (
        by_role[reaction_pb2.ReactionRole.REAGENT].identifiers[0].value == "solvent-a"
    )
    assert (
        by_role[reaction_pb2.ReactionRole.REACTANT].identifiers[0].value == "reactant-a"
    )


def test_reaction_without_variation_uses_shared_reactant_input(tmp_path):
    """Reaction-level IDs remain recoverable when VARIATION is absent."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES>
            <MOLECULE ID="R1"><NAME>reactant-a</NAME></MOLECULE>
            <MOLECULE ID="R2"><NAME>reactant-b</NAME></MOLECULE>
            <MOLECULE ID="P1"><NAME>product</NAME></MOLECULE>
          </MOLECULES>
          <REACTIONS><REACTION ID="RXN">
            <REACTANT_ID>R1</REACTANT_ID>
            <REACTANT_ID>R2</REACTANT_ID>
            <PRODUCT_ID>P1</PRODUCT_ID>
          </REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "no_variation_ids.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        description="No-variation regression test",
        person_name="Test Scientist",
        email="test@example.com",
        created_date="2024-01-15",
    )

    assert len(dataset.reactions) == 1
    assert list(dataset.reactions[0].inputs) == ["REACTANT_IDS"]
    assert len(dataset.reactions[0].inputs["REACTANT_IDS"].components) == 2
    assert len(dataset.reactions[0].outcomes[0].products) == 1
    validations.validate_datasets({"_COMBINED": dataset})


def test_reaction_without_variation_non_smiles_needs_no_validate(tmp_path):
    """A non-SMILES identifier-only reaction is emitted but does not validate."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES/>
          <REACTIONS><REACTION ID="RXN">
            <RXNSTRUCTURE format="rinchi">RInChI=1.00.1S/</RXNSTRUCTURE>
          </REACTION></REACTIONS>
        </UDM>
    """)
    p = tmp_path / "no_variation_rinchi.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        description="Identifier-only regression test",
        person_name="Test Scientist",
        email="test@example.com",
        created_date="2024-01-15",
    )

    assert len(dataset.reactions) == 1
    identifier = dataset.reactions[0].identifiers[0]
    assert identifier.value == "RInChI=1.00.1S/"
    assert identifier.type == reaction_pb2.ReactionIdentifier.RINCHI
    with pytest.raises(validations.ValidationError, match="at least 1 reaction input"):
        validations.validate_datasets({"_COMBINED": dataset})


def test_include_udm_xml_preserves_reaction_and_parent_context(tmp_path):
    """Opt-in XML metadata is scoped correctly and does not alter provenance."""
    xml = textwrap.dedent("""\
        <UDM>
          <LEGAL><TITLE>Test</TITLE><DOI>10.1000/global</DOI></LEGAL>
          <CITATIONS>
            <CITATION ID="C1"><DOI>10.1000/variation</DOI></CITATION>
          </CITATIONS>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1"><VARIATION CIT_ID="C1">
              <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
              <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
            </VARIATION></REACTION>
            <REACTION ID="R2"><VARIATION>
              <REACTANT><MOLECULE MOL_ID="M1"/></REACTANT>
              <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
            </VARIATION></REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "xml_metadata.xml"
    p.write_text(xml)
    dataset = conv.convert(p, include_udm_xml=True)
    without_xml = conv.convert(p)

    assert dataset.reactions[0].provenance.doi == "10.1000/variation"
    assert dataset.reactions[1].provenance.doi == "10.1000/global"
    first = dataset.reactions[0].provenance.reaction_metadata
    second = dataset.reactions[1].provenance.reaction_metadata
    assert 'ID="R1"' in first["udm_reaction_xml"].string_value
    assert 'ID="R2"' in second["udm_reaction_xml"].string_value
    parent_xml = first["udm_parent_xml"].string_value
    assert "<LEGAL>" in parent_xml
    assert "<CITATIONS>" in parent_xml
    assert "<MOLECULES" not in parent_xml
    assert "<REACTIONS" not in parent_xml
    assert not without_xml.reactions[0].provenance.reaction_metadata
    assert conv.parse_args(["--input", str(p), "--include-udm-xml"]).include_udm_xml


def test_free_text_preparation_is_procedure_details(tmp_path):
    """Unknown PREPARATION text is procedure notes, not the reaction environment."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <REACTANT_ID>M1</REACTANT_ID>
              <VARIATION>
                <CONDITIONS>
                  <PREPARATION>Long literature procedure text.</PREPARATION>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "prep_custom.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    env = dataset.reactions[0].setup.environment
    assert env.type == reaction_pb2.ReactionSetup.ReactionEnvironment.UNSPECIFIED
    assert env.details == ""
    assert "literature procedure" in dataset.reactions[0].notes.procedure_details
    assert "literature procedure" not in dataset.reactions[0].conditions.details


def test_multiple_preparation_texts_joined(tmp_path):
    """PREPARATION on CONDITIONS and CONDITION_GROUP all land in procedure_details."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <CONDITIONS>
                  <PREPARATION>Outer procedure step.</PREPARATION>
                  <CONDITION_GROUP>
                    <PREPARATION>Inner procedure step.</PREPARATION>
                    <TEMPERATURE unit="degC"><exact>25</exact></TEMPERATURE>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "dual_prep.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        person_name=SAMPLE_DEPOSITOR["person_name"],
        email=SAMPLE_DEPOSITOR["email"],
        created_date=SAMPLE_DEPOSITOR["created_date"],
    )
    procedure = dataset.reactions[0].notes.procedure_details
    assert "Outer procedure step." in procedure
    assert "Inner procedure step." in procedure
    assert "Inner procedure step." not in dataset.reactions[0].conditions.details


def test_condition_group_preparation_is_procedure_details(tmp_path):
    """Free-text PREPARATION inside CONDITION_GROUP is notes, not environment."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <PREPARATION>General procedure: stir.</PREPARATION>
                    <TEMPERATURE unit="degC"><exact>25</exact></TEMPERATURE>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "prep_in_group.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    reaction = dataset.reactions[0]
    assert reaction.setup.environment.type == (
        reaction_pb2.ReactionSetup.ReactionEnvironment.UNSPECIFIED
    )
    assert "General procedure" in reaction.notes.procedure_details


def test_bare_rxnstructure_defaults_to_rxn(tmp_path):
    """An unattributed RXNSTRUCTURE is format rxn, and its text is not stripped."""
    xml = """\
<UDM>
  <LEGAL><TITLE>Test</TITLE></LEGAL>
  <MOLECULES/>
  <REACTIONS><REACTION ID="RXN">
    <RXNSTRUCTURE><![CDATA[$RXN
JUNK
]]></RXNSTRUCTURE>
  </REACTION></REACTIONS>
</UDM>
"""
    p = tmp_path / "bare_rxn.xml"
    p.write_text(xml)
    dataset = conv.convert(p)
    identifier = dataset.reactions[0].identifiers[0]
    assert identifier.type == reaction_pb2.ReactionIdentifier.CUSTOM
    assert identifier.details == "rxn"
    assert identifier.value.startswith("$RXN\n")


def test_sample_mass_and_volume_use_schema_defaults(tmp_path):
    """Omitted SAMPLE_MASS and VOLUME units follow the XSD defaults g and L."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <REACTANT>
                  <MOLECULE MOL_ID="M1"/>
                  <SAMPLE_MASS>1.5</SAMPLE_MASS>
                </REACTANT>
                <SOLVENT>
                  <MOLECULE MOL_ID="M1"/>
                  <VOLUME>0.01</VOLUME>
                </SOLVENT>
                <REAGENT>
                  <MOLECULE MOL_ID="M1"/>
                  <SAMPLE_MASS unit="gr">2</SAMPLE_MASS>
                </REAGENT>
                <CATALYST>
                  <MOLECULE MOL_ID="M1"/>
                  <VOLUME unit="cm^3">3</VOLUME>
                </CATALYST>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "default_units.xml"
    p.write_text(xml)
    components = {
        c.reaction_role: c
        for c in next(iter(conv.convert(p).reactions[0].inputs.values())).components
    }
    reactant = components[reaction_pb2.ReactionRole.REACTANT]
    assert reactant.amount.mass.units == reaction_pb2.Mass.GRAM
    assert reactant.amount.mass.value == pytest.approx(1.5)
    solvent = components[reaction_pb2.ReactionRole.SOLVENT]
    assert solvent.amount.volume.units == reaction_pb2.Volume.LITER
    assert solvent.amount.volume.value == pytest.approx(0.01)
    catalyst = components[reaction_pb2.ReactionRole.CATALYST]
    assert catalyst.amount.volume.units == reaction_pb2.Volume.MILLILITER
    assert catalyst.amount.volume.value == pytest.approx(3)
    reagent = components[reaction_pb2.ReactionRole.REAGENT]
    assert reagent.amount.WhichOneof("kind") == "unmeasured"
    assert "gr" in reagent.amount.unmeasured.details


def test_pressure_pascal_and_time_day(tmp_path):
    """Pa and d map through ord_schema.units onto the pressure and time fields."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <PRODUCT_ID>M1</PRODUCT_ID>
              <VARIATION>
                <REAGENT><MOLECULE MOL_ID="M1"/></REAGENT>
                <CONDITIONS>
                  <CONDITION_GROUP>
                    <PRESSURE unit="Pa"><exact>101325</exact></PRESSURE>
                    <TIME unit="d"><exact>2</exact></TIME>
                  </CONDITION_GROUP>
                </CONDITIONS>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "pa_day.xml"
    p.write_text(xml)
    reaction = conv.convert(p).reactions[0]
    pressure = reaction.conditions.pressure.setpoint
    assert pressure.value == pytest.approx(101325)
    assert pressure.units == reaction_pb2.Pressure.PASCAL
    assert reaction.outcomes[0].reaction_time.units == reaction_pb2.Time.DAY
    assert reaction.outcomes[0].reaction_time.value == pytest.approx(2)
    assert conv._unit_enum("KPa", reaction_pb2.Pressure) == (
        reaction_pb2.Pressure.KILOPASCAL
    )
    assert conv._unit_enum("mmHg", reaction_pb2.Pressure) == reaction_pb2.Pressure.MM_HG
    assert conv._unit_enum("gr", reaction_pb2.Mass) is None


def test_scientist_email_gap_does_not_copy_depositor_identity(tmp_path):
    """--email fills record_created only; username and ORCID stay off the scientist."""
    xml = textwrap.dedent("""\
        <?xml version="1.0" encoding="UTF-8"?>
        <UDM version="6.0.0">
          <LEGAL><TITLE>Test</TITLE></LEGAL>
          <MOLECULES><MOLECULE ID="M1"><NAME>A</NAME></MOLECULE></MOLECULES>
          <REACTIONS>
            <REACTION ID="R1">
              <VARIATION>
                <SCIENTIST><NAME>Grace Hopper</NAME></SCIENTIST>
                <PRODUCT><MOLECULE MOL_ID="M1"/></PRODUCT>
              </VARIATION>
            </REACTION>
          </REACTIONS>
        </UDM>
    """)
    p = tmp_path / "scientist_email_gap.xml"
    p.write_text(xml)
    dataset = conv.convert(
        p,
        username="ada",
        orcid="0000-0002-1825-0097",
        email="ada@example.com",
    )
    experimenter = dataset.reactions[0].provenance.experimenter
    created = dataset.reactions[0].provenance.record_created.person
    assert experimenter.name == "Grace Hopper"
    assert experimenter.email == ""
    assert experimenter.username == ""
    assert created.name == "Grace Hopper"
    assert created.email == "ada@example.com"
    assert created.username == ""
    assert created.orcid == ""

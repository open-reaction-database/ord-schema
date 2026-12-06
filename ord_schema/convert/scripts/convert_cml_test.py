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
"""Tests for convert_cml."""

import pathlib
import re
import xml.etree.ElementTree as ET

import pytest
from google.protobuf import text_format
from rdkit import Chem

from ord_schema import message_helpers
from ord_schema.convert.scripts import convert_cml
from ord_schema.proto import dataset_pb2, reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"
USPTO_EXCERPT = TESTDATA / "uspto_excerpt.cml"
CML = "{http://www.xml-cml.org/schema}"

SUZUKI_CML = """<?xml version="1.0" encoding="UTF-8"?>
<reactionList xmlns="http://www.xml-cml.org/schema"
    xmlns:nonSi="http://www.xml-cml.org/unit/nonSi/"
    xmlns:unit="http://www.xml-cml.org/unit/"
    xmlns:cmlDict="http://www.xml-cml.org/dictionary/cml/"
    xmlns:ext="http://example.com/extension"
    title="Suzuki couplings">
  <description>A test set.</description>
  <reaction id="suzuki">
    <name>Suzuki coupling</name>
    <identifier convention="daylight:smiles"
        value="Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"/>
    <reactantList>
      <reactant role="reactant" count="1">
        <molecule id="bromobenzene">
          <name>bromobenzene</name>
          <identifier convention="daylight:smiles" value="Brc1ccccc1"/>
        </molecule>
        <amount units="unit:mmol">1.0</amount>
      </reactant>
      <reactant title="boronic acid" count="1.5">
        <molecule>
          <name>phenylboronic acid</name>
          <identifier convention="iupac:inchi"
              value="InChI=1S/C6H7BO2/c8-7(9)6-4-2-1-3-5-6/h1-5,8-9H"/>
        </molecule>
        <amount units="nonSi:mg">183</amount>
      </reactant>
    </reactantList>
    <substanceList>
      <substance role="solvent">
        <molecule>
          <name>toluene</name>
          <identifier convention="daylight:smiles" value="Cc1ccccc1"/>
        </molecule>
        <amount units="unit:mL">5</amount>
      </substance>
      <substance role="subst:catalyst">
        <molecule><name>Pd(PPh3)4</name></molecule>
      </substance>
      <substanceList type="solution" title="base">
        <substance role="reagent">
          <molecule>
            <name>potassium carbonate</name>
            <identifier convention="daylight:smiles" value="O=C([O-])[O-].[K+].[K+]"/>
          </molecule>
          <amount units="unit:mmol">2</amount>
        </substance>
        <substance role="solvent">
          <molecule>
            <name>water</name>
            <identifier convention="daylight:smiles" value="O"/>
          </molecule>
          <amount units="unit:mL">1</amount>
        </substance>
      </substanceList>
    </substanceList>
    <conditionList>
      <scalar dictRef="cmlDict:temperature" units="nonSi:degreesC"
          errorValue="2">80</scalar>
      <scalar dictRef="cmlDict:pressure" units="nonSi:atm">1</scalar>
      <scalar dictRef="cmlDict:time" units="nonSi:hr">12</scalar>
      <scalar dictRef="cmlDict:volume" units="unit:mL">6</scalar>
      <description>Degassed with argon.</description>
    </conditionList>
    <productList>
      <product state="solid">
        <molecule>
          <name>biphenyl</name>
          <identifier convention="daylight:smiles" value="c1ccc(-c2ccccc2)cc1"/>
        </molecule>
        <amount units="nonSi:mg">139</amount>
        <amount units="unit:percent">90</amount>
      </product>
    </productList>
    <ext:note>Not CML.</ext:note>
  </reaction>
</reactionList>
"""

ACETALDEHYDE_MOLBLOCK = Chem.MolToMolBlock(Chem.MolFromSmiles("CC=O"))

# Every field here is one export writes and import reads back; the product
# also carries ACETALDEHYDE_MOLBLOCK, added in _round_trip_reaction.
ROUND_TRIP_REACTION = f"""
identifiers {{ type: REACTION_SMILES value: "CCO>>CC=O" }}
identifiers {{ type: REACTION_TYPE value: "oxidation" }}
identifiers {{ type: CUSTOM details: "internal code" value: "RX-7" }}
inputs {{
  key: "ethanol"
  value {{
    components {{
      identifiers {{ type: NAME value: "ethanol" }}
      identifiers {{ type: SMILES value: "CCO" }}
      identifiers {{ type: CAS_NUMBER value: "64-17-5" }}
      amount {{ moles {{ value: 2.5 units: MILLIMOLE }} }}
      reaction_role: REACTANT
    }}
  }}
}}
inputs {{
  key: "oxidant solution"
  value {{
    components {{
      identifiers {{ type: NAME value: "PCC" }}
      identifiers {{ type: IUPAC_NAME value: "pyridinium chlorochromate" }}
      amount {{ mass {{ value: 0.75 units: GRAM }} }}
      reaction_role: REAGENT
    }}
    components {{
      identifiers {{ type: NAME value: "dichloromethane" }}
      identifiers {{ type: SMILES value: "ClCCl" }}
      amount {{ volume {{ value: 10 units: MILLILITER }} }}
      reaction_role: SOLVENT
    }}
  }}
}}
inputs {{
  key: "sieves"
  value {{
    components {{
      identifiers {{ type: NAME value: "molecular sieves" }}
      identifiers {{ type: CUSTOM details: "vendor code" value: "MS-4A" }}
      amount {{
        unmeasured {{ type: CUSTOM details: "{convert_cml.NO_AMOUNT_DETAILS}" }}
      }}
      reaction_role: REAGENT
      texture {{ type: SOLID }}
    }}
  }}
}}
conditions {{
  temperature {{ setpoint {{ value: 25 precision: 1 units: CELSIUS }} }}
  pressure {{ setpoint {{ value: 1 units: ATMOSPHERE }} }}
  ph: 7.5
  details: "under nitrogen"
}}
notes {{ procedure_details: "Stir, then filter." }}
outcomes {{
  reaction_time {{ value: 3 units: HOUR }}
  products {{
    identifiers {{ type: SMILES value: "CC=O" }}
    measurements {{ type: YIELD percentage {{ value: 85 }} }}
    measurements {{
      type: AMOUNT
      amount {{ mass {{ value: 81.5 units: MILLIGRAM }} }}
    }}
    reaction_role: PRODUCT
    texture {{ type: LIQUID }}
  }}
}}
reaction_id: "ord-0123456789abcdef0123456789abcdef"
"""


def _write(tmp_path: pathlib.Path, text: str, name: str = "input.cml") -> pathlib.Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _import_text(text: str) -> list[reaction_pb2.Reaction]:
    root = ET.fromstring(text)  # noqa: S314
    return convert_cml.cml_to_reactions(root)


def _round_trip_reaction() -> reaction_pb2.Reaction:
    reaction = text_format.Parse(ROUND_TRIP_REACTION, reaction_pb2.Reaction())
    reaction.outcomes[0].products[0].identifiers.add(
        type="MOLBLOCK", value=ACETALDEHYDE_MOLBLOCK
    )
    return reaction


def _input_compound(reaction: reaction_pb2.Reaction, key: str) -> reaction_pb2.Compound:
    components = reaction.inputs[key].components
    assert len(components) == 1
    return components[0]


@pytest.fixture(name="suzuki")
def suzuki_fixture(tmp_path):
    return convert_cml.cml_to_dataset(_write(tmp_path, SUZUKI_CML))


# ---------------------------------------------------------------------------
# Import
# ---------------------------------------------------------------------------


def test_import_dataset_name_and_description(suzuki):
    assert suzuki.name == "Suzuki couplings"
    assert suzuki.description == "A test set."
    assert len(suzuki.reactions) == 1


def test_import_inputs_and_roles(suzuki):
    reaction = suzuki.reactions[0]
    assert set(reaction.inputs) == {
        "bromobenzene",
        "boronic acid",
        "toluene",
        "Pd(PPh3)4",
        "base",
    }
    roles = reaction_pb2.ReactionRole
    assert _input_compound(reaction, "bromobenzene").reaction_role == roles.REACTANT
    assert _input_compound(reaction, "boronic acid").reaction_role == roles.REACTANT
    assert _input_compound(reaction, "toluene").reaction_role == roles.SOLVENT
    assert _input_compound(reaction, "Pd(PPh3)4").reaction_role == roles.CATALYST


def test_import_amounts(suzuki):
    reaction = suzuki.reactions[0]
    assert _input_compound(reaction, "bromobenzene").amount.moles == reaction_pb2.Moles(
        value=1, units=reaction_pb2.Moles.MILLIMOLE
    )
    assert _input_compound(reaction, "boronic acid").amount.mass == reaction_pb2.Mass(
        value=183, units=reaction_pb2.Mass.MILLIGRAM
    )
    assert _input_compound(reaction, "toluene").amount.volume == reaction_pb2.Volume(
        value=5, units=reaction_pb2.Volume.MILLILITER
    )
    unmeasured = _input_compound(reaction, "Pd(PPh3)4").amount.unmeasured
    assert unmeasured.type == reaction_pb2.UnmeasuredAmount.CUSTOM
    assert unmeasured.details == convert_cml.NO_AMOUNT_DETAILS


def test_import_solution_is_one_input(suzuki):
    components = suzuki.reactions[0].inputs["base"].components
    assert [component.identifiers[0].value for component in components] == [
        "potassium carbonate",
        "water",
    ]
    assert [component.reaction_role for component in components] == [
        reaction_pb2.ReactionRole.REAGENT,
        reaction_pb2.ReactionRole.SOLVENT,
    ]


def test_import_identifiers(suzuki):
    reaction = suzuki.reactions[0]
    boronic_acid = _input_compound(reaction, "boronic acid")
    assert [
        (identifier.type, identifier.value) for identifier in boronic_acid.identifiers
    ] == [
        (reaction_pb2.CompoundIdentifier.NAME, "phenylboronic acid"),
        (
            reaction_pb2.CompoundIdentifier.INCHI,
            "InChI=1S/C6H7BO2/c8-7(9)6-4-2-1-3-5-6/h1-5,8-9H",
        ),
    ]
    assert [
        (identifier.type, identifier.value) for identifier in reaction.identifiers
    ] == [
        (reaction_pb2.ReactionIdentifier.REACTION_TYPE, "Suzuki coupling"),
        (
            reaction_pb2.ReactionIdentifier.REACTION_SMILES,
            "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
        ),
    ]


def test_import_conditions(suzuki):
    reaction = suzuki.reactions[0]
    assert reaction.conditions.temperature.setpoint == reaction_pb2.Temperature(
        value=80, precision=2, units=reaction_pb2.Temperature.CELSIUS
    )
    assert reaction.conditions.pressure.setpoint == reaction_pb2.Pressure(
        value=1, units=reaction_pb2.Pressure.ATMOSPHERE
    )
    assert reaction.outcomes[0].reaction_time == reaction_pb2.Time(
        value=12, units=reaction_pb2.Time.HOUR
    )
    assert reaction.conditions.details == "cmlDict:volume: 6 mL; Degassed with argon."


def test_import_product(suzuki):
    (product,) = suzuki.reactions[0].outcomes[0].products
    assert product.reaction_role == reaction_pb2.ReactionRole.PRODUCT
    assert product.texture.type == reaction_pb2.Texture.SOLID
    amount, product_yield = product.measurements
    assert amount.type == reaction_pb2.ProductMeasurement.AMOUNT
    assert amount.amount.mass == reaction_pb2.Mass(
        value=139, units=reaction_pb2.Mass.MILLIGRAM
    )
    assert product_yield.type == reaction_pb2.ProductMeasurement.YIELD
    assert product_yield.percentage.value == 90


def test_import_logs_what_it_does_not_map(tmp_path, caplog):
    convert_cml.cml_to_dataset(_write(tmp_path, SUZUKI_CML))
    assert "CML reaction 0 (id 'suzuki'): not mapped:" in caplog.text
    assert "reactant/@count '1.5'" in caplog.text
    assert "reaction/ext:note" in caplog.text
    assert (
        "conditionList/scalar 'cmlDict:volume: 6 mL' (kept in details)" in caplog.text
    )
    # A count of one is the default stoichiometry, so it is not reported.
    assert "@count '1'" not in caplog.text


def test_import_provenance_flags(tmp_path):
    dataset = convert_cml.cml_to_dataset(
        _write(tmp_path, SUZUKI_CML),
        name="override",
        person_name="Ada Lovelace",
        email="ada@example.com",
        created_date="2024-01-15",
    )
    assert dataset.name == "override"
    record_created = dataset.reactions[0].provenance.record_created
    assert record_created.person.name == "Ada Lovelace"
    assert record_created.person.email == "ada@example.com"
    assert record_created.time.value == "2024-01-15"


def test_import_without_provenance_flags_leaves_provenance_unset(suzuki):
    assert not suzuki.reactions[0].HasField("provenance")


def test_import_spectators_default_to_reagent():
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <spectatorList>
            <spectator><molecule><name>cofactor</name></molecule></spectator>
            <spectator role="solvent">
              <molecule><name>water</name></molecule>
            </spectator>
          </spectatorList>
        </reaction>"""
    )
    assert _input_compound(reaction, "cofactor").reaction_role == (
        reaction_pb2.ReactionRole.REAGENT
    )
    assert _input_compound(reaction, "water").reaction_role == (
        reaction_pb2.ReactionRole.SOLVENT
    )


def test_import_unknown_role_is_logged(caplog):
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <substanceList>
            <substance role="subst:indicator">
              <molecule><name>phenolphthalein</name></molecule>
            </substance>
          </substanceList>
          <productList>
            <product role="spectator"><molecule><name>salt</name></molecule></product>
          </productList>
        </reaction>"""
    )
    assert _input_compound(reaction, "phenolphthalein").reaction_role == (
        reaction_pb2.ReactionRole.REAGENT
    )
    assert reaction.outcomes[0].products[0].reaction_role == (
        reaction_pb2.ReactionRole.PRODUCT
    )
    assert "substance/@role 'subst:indicator' (recorded as REAGENT)" in caplog.text
    assert "product/@role 'spectator' (recorded as PRODUCT)" in caplog.text


def test_import_amounts_with_units_in_text(caplog):
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant>
              <molecule><name>A</name></molecule>
              <amount>2.42 mmol</amount>
              <amount>0.52 g</amount>
              <amount>75%</amount>
            </reactant>
          </reactantList>
          <productList>
            <product>
              <molecule><name>B</name></molecule>
              <amount>75%</amount>
              <amount>quantitative</amount>
            </product>
          </productList>
        </reaction>"""
    )
    # The mass is kept over the moles listed before it.
    assert _input_compound(reaction, "A").amount.mass == reaction_pb2.Mass(
        value=0.52, units=reaction_pb2.Mass.GRAM
    )
    (product_yield,) = reaction.outcomes[0].products[0].measurements
    assert product_yield.percentage.value == 75
    assert "reactant/amount '2.42 mmol' (one amount per compound)" in caplog.text
    assert "reactant/amount '75%' (percentage on an input)" in caplog.text
    assert "product/amount 'quantitative' (unreadable value or units)" in caplog.text


def test_import_reaction_yield_attribute(caplog):
    one, two = _import_text(
        f"""<reactionList xmlns="{CML[1:-1]}">
          <reaction yield="0.85">
            <productList><product><molecule><name>A</name></molecule></product></productList>
          </reaction>
          <reaction yield="0.5">
            <productList>
              <product><molecule><name>A</name></molecule></product>
              <product><molecule><name>B</name></molecule></product>
            </productList>
          </reaction>
        </reactionList>"""
    )
    (measurement,) = one.outcomes[0].products[0].measurements
    assert measurement.type == reaction_pb2.ProductMeasurement.YIELD
    assert measurement.percentage.value == pytest.approx(85)
    assert not two.outcomes[0].products[0].measurements
    assert "reaction/@yield '0.5' (no single product without a yield)" in caplog.text


def test_import_molecule_references(caplog):
    (reaction,) = _import_text(
        f"""<cml xmlns="{CML[1:-1]}">
          <moleculeList>
            <molecule id="water">
              <name>water</name>
              <identifier convention="daylight:smiles" value="O"/>
            </molecule>
            <molecule id="twin"><name>first</name></molecule>
            <molecule id="twin"><name>second</name></molecule>
          </moleculeList>
          <reaction>
            <reactantList>
              <reactant><molecule ref="water"/></reactant>
              <reactant ref="twin"/>
              <reactant title="mystery"><molecule ref="missing"/></reactant>
              <reactant><molecule ref="water" title="aqua"/></reactant>
              <reactant><molecule ref="absent" title="lost"/></reactant>
            </reactantList>
          </reaction>
        </cml>"""
    )
    water = _input_compound(reaction, "water")
    assert [identifier.value for identifier in water.identifiers] == ["water", "O"]
    # A title beside a reference is a name; the referenced structure still resolves.
    aqua = _input_compound(reaction, "aqua")
    assert [identifier.value for identifier in aqua.identifiers] == [
        "aqua",
        "water",
        "O",
    ]
    lost = _input_compound(reaction, "lost")
    assert [identifier.value for identifier in lost.identifiers] == ["lost"]
    assert "molecule/@ref 'absent' (no unique molecule with that id)" in caplog.text
    # Neither an ambiguous nor a dangling reference resolves; the title wins over
    # the reference as the name.
    assert _input_compound(reaction, "twin").identifiers[0].value == "twin"
    assert _input_compound(reaction, "mystery").identifiers[0].value == "mystery"
    assert "molecule/@ref 'twin' (no unique molecule with that id)" in caplog.text
    assert "molecule/@ref 'missing' (no unique molecule with that id)" in caplog.text


def test_import_atom_arrays():
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant title="ethanol">
              <molecule>
                <atomArray atomID="a1 a2 a3" elementType="C C O" hydrogenCount="3 2 1"/>
                <bondArray atomRef1="a1 a2" atomRef2="a2 a3" order="1 1"/>
              </molecule>
            </reactant>
            <reactant title="pyridine">
              <molecule>
                <atomArray>
                  <atom id="a1" elementType="C" hydrogenCount="1"/>
                  <atom id="a2" elementType="C" hydrogenCount="1"/>
                  <atom id="a3" elementType="C" hydrogenCount="1"/>
                  <atom id="a4" elementType="N" hydrogenCount="0"/>
                  <atom id="a5" elementType="C" hydrogenCount="1"/>
                  <atom id="a6" elementType="C" hydrogenCount="1"/>
                </atomArray>
                <bondArray>
                  <bond atomRefs2="a1 a2" order="A"/>
                  <bond atomRefs2="a2 a3" order="A"/>
                  <bond atomRefs2="a3 a4" order="A"/>
                  <bond atomRefs2="a4 a5" order="A"/>
                  <bond atomRefs2="a5 a6" order="A"/>
                  <bond atomRefs2="a6 a1" order="A"/>
                </bondArray>
              </molecule>
            </reactant>
            <reactant title="ammonium">
              <molecule>
                <atomArray>
                  <atom id="n" elementType="N" formalCharge="1"/>
                  <atom id="h1" elementType="H"/>
                </atomArray>
                <bondArray><bond atomRefs2="n h1" order="S"/></bondArray>
              </molecule>
            </reactant>
          </reactantList>
        </reaction>"""
    )
    smiles = {
        key: _input_compound(reaction, key).identifiers[0].value
        for key in reaction.inputs
    }
    assert smiles == {"ethanol": "CCO", "pyridine": "c1ccncc1", "ammonium": "[NH4+]"}


def test_import_spin_multiplicity(caplog):
    _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant>
              <molecule spinMultiplicity="1" formalCharge="0">
                <name>water</name>
              </molecule>
            </reactant>
            <reactant>
              <molecule spinMultiplicity="3"><name>oxygen</name></molecule>
            </reactant>
          </reactantList>
        </reaction>"""
    )
    assert "not mapped: molecule/@spinMultiplicity '3'" in caplog.text
    assert "'1'" not in caplog.text


def test_import_atom_arrays_that_do_not_read(caplog):
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant title="unknown element">
              <molecule>
                <atomArray><atom id="a1" elementType="Xx"/></atomArray>
              </molecule>
            </reactant>
            <reactant title="pentavalent carbon">
              <molecule>
                <atomArray>
                  <atom id="a1" elementType="C" hydrogenCount="5"/>
                </atomArray>
              </molecule>
            </reactant>
            <reactant title="chiral">
              <molecule>
                <atomArray>
                  <atom id="a1" elementType="C" hydrogenCount="4">
                    <atomParity atomRefs4="a1 a1 a1 a1">1</atomParity>
                  </atom>
                </atomArray>
              </molecule>
            </reactant>
          </reactantList>
        </reaction>"""
    )
    unknown = _input_compound(reaction, "unknown element")
    assert [identifier.value for identifier in unknown.identifiers] == [
        "unknown element"
    ]
    assert "molecule/atomArray (unknown element 'Xx')" in caplog.text
    assert "molecule/atomArray (structure does not sanitize)" in caplog.text
    assert "molecule/atomParity (stereochemistry not read)" in caplog.text
    assert _input_compound(reaction, "chiral").identifiers[0].value == "C"


def test_import_identifier_conventions():
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant title="acetone">
              <molecule>
                <name convention="iupac:name">propan-2-one</name>
                <name convention="cas:regno">67-64-1</name>
                <identifier dictRef="cml:smiles" value="CC(C)=O"/>
                <identifier value="InChI=1S/C3H6O/c1-3(2)4/h1-2H3"/>
                <identifier convention="iupac:inchikey">
                  CSCPPACGZOOCGX-UHFFFAOYSA-N
                </identifier>
                <identifier convention="pubchem:cid" value="180"/>
                <identifier convention="local:catalog" value="A-1"/>
              </molecule>
            </reactant>
          </reactantList>
        </reaction>"""
    )
    identifier = reaction_pb2.CompoundIdentifier
    assert [
        (item.type, item.value, item.details)
        for item in _input_compound(reaction, "acetone").identifiers
    ] == [
        (identifier.IUPAC_NAME, "propan-2-one", ""),
        (identifier.CAS_NUMBER, "67-64-1", ""),
        (identifier.SMILES, "CC(C)=O", ""),
        (identifier.INCHI, "InChI=1S/C3H6O/c1-3(2)4/h1-2H3", ""),
        (identifier.INCHI_KEY, "CSCPPACGZOOCGX-UHFFFAOYSA-N", ""),
        (identifier.PUBCHEM_CID, "180", ""),
        (identifier.CUSTOM, "A-1", "local:catalog"),
    ]


def test_import_unnamespaced_document():
    (reaction,) = _import_text(
        """<reaction>
          <reactantList>
            <reactant><molecule><name>A</name></molecule></reactant>
          </reactantList>
        </reaction>"""
    )
    assert list(reaction.inputs) == ["A"]


def test_import_duplicate_input_names_get_suffixes():
    (reaction,) = _import_text(
        f"""<reaction xmlns="{CML[1:-1]}">
          <reactantList>
            <reactant><molecule><name>A</name></molecule></reactant>
            <reactant><molecule><name>A</name></molecule></reactant>
            <reactant><molecule><name>A</name></molecule></reactant>
          </reactantList>
        </reaction>"""
    )
    assert set(reaction.inputs) == {"A", "A (2)", "A (3)"}


def test_import_reaction_scheme_steps_are_separate_reactions(caplog):
    reactions = _import_text(
        f"""<reactionScheme xmlns="{CML[1:-1]}">
          <reactionStepList>
            <reaction id="step1"/>
            <reaction id="step2"/>
          </reactionStepList>
        </reactionScheme>"""
    )
    assert len(reactions) == 2
    assert "their order and grouping are not kept" in caplog.text


def test_import_missing_file_exits(tmp_path):
    with pytest.raises(SystemExit, match=r"^1$"):
        convert_cml.cml_to_dataset(tmp_path / "missing.cml")


def test_import_invalid_xml_exits(tmp_path, caplog):
    with pytest.raises(SystemExit, match=r"^1$"):
        convert_cml.cml_to_dataset(_write(tmp_path, "<reaction>"))
    assert "Failed to parse XML" in caplog.text


# ---------------------------------------------------------------------------
# USPTO excerpt (NextMove patent CML)
# ---------------------------------------------------------------------------


def test_uspto_excerpt():
    dataset = convert_cml.cml_to_dataset(USPTO_EXCERPT)
    assert len(dataset.reactions) == 2
    hydrogenation = dataset.reactions[0]
    roles = {
        key: _input_compound(hydrogenation, key).reaction_role
        for key in hydrogenation.inputs
    }
    starting_material = (
        "Tert-butyl 2-fluoro-4-(2-(methylamino)-3-nitropyridin-4-yloxy)phenylcarbamate"
    )
    assert roles == {
        starting_material: reaction_pb2.ReactionRole.REACTANT,
        "ethanol": reaction_pb2.ReactionRole.SOLVENT,
        "Pd/C": reaction_pb2.ReactionRole.CATALYST,
    }
    ethanol = _input_compound(hydrogenation, "ethanol")
    assert ethanol.amount.volume == reaction_pb2.Volume(
        value=600, units=reaction_pb2.Volume.MILLILITER
    )
    assert [identifier.type for identifier in ethanol.identifiers] == [
        reaction_pb2.CompoundIdentifier.NAME,
        reaction_pb2.CompoundIdentifier.SMILES,
        reaction_pb2.CompoundIdentifier.INCHI,
    ]
    (product,) = dataset.reactions[1].outcomes[0].products
    assert [measurement.type for measurement in product.measurements] == [
        reaction_pb2.ProductMeasurement.AMOUNT,
        reaction_pb2.ProductMeasurement.YIELD,
    ]
    assert product.measurements[1].percentage.value == 100


def test_uspto_excerpt_logs_extensions(caplog):
    convert_cml.cml_to_dataset(USPTO_EXCERPT)
    assert "reaction/dl:reactionSmiles" in caplog.text
    assert "reactant/amount/@dl:propertyType (x2)" in caplog.text
    assert "product/amount '100.1' (unreadable value or units)" in caplog.text


def test_uspto_excerpt_round_trip(caplog):
    dataset = convert_cml.cml_to_dataset(USPTO_EXCERPT)
    caplog.clear()
    exported = convert_cml.dataset_to_cml(dataset)
    assert "not exported" not in caplog.text
    reimported = convert_cml.cml_to_reactions(ET.fromstring(exported))  # noqa: S314
    assert list(reimported) == list(dataset.reactions)


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------


def test_round_trip_from_ord(caplog):
    dataset = dataset_pb2.Dataset(
        name="oxidations",
        description="ORD to CML and back",
        reactions=[_round_trip_reaction()],
    )
    exported = convert_cml.dataset_to_cml(dataset)
    assert not caplog.records
    root = ET.fromstring(exported)  # noqa: S314
    reimported = dataset_pb2.Dataset(
        name=root.get("title"),
        description=root.findtext(f"{CML}description"),
        reactions=convert_cml.cml_to_reactions(root),
    )
    assert reimported == dataset


@pytest.mark.parametrize(
    "identifier_type",
    reaction_pb2.CompoundIdentifier.CompoundIdentifierType.values(),
    ids=reaction_pb2.CompoundIdentifier.CompoundIdentifierType.keys(),
)
def test_round_trip_compound_identifier_types(identifier_type):
    identifier = reaction_pb2.CompoundIdentifier(
        type=identifier_type, value="v1", details="d"
    )
    if identifier_type in convert_cml._COMPOUND_TYPES_WITHOUT_DETAILS:
        identifier.ClearField("details")
    reaction = reaction_pb2.Reaction()
    reaction.inputs["A"].components.add(
        identifiers=[identifier],
        reaction_role="REAGENT",
        amount={
            "unmeasured": {"type": "CUSTOM", "details": convert_cml.NO_AMOUNT_DETAILS}
        },
    )
    root = ET.fromstring(convert_cml.reactions_to_cml([reaction]))  # noqa: S314
    assert convert_cml.cml_to_reactions(root) == [reaction]


@pytest.mark.parametrize(
    "identifier_type",
    reaction_pb2.ReactionIdentifier.ReactionIdentifierType.values(),
    ids=reaction_pb2.ReactionIdentifier.ReactionIdentifierType.keys(),
)
def test_round_trip_reaction_identifier_types(identifier_type):
    identifier = reaction_pb2.ReactionIdentifier(
        type=identifier_type, value="v1", details="d"
    )
    if identifier_type in convert_cml._REACTION_TYPES_WITHOUT_DETAILS:
        identifier.ClearField("details")
    reaction = reaction_pb2.Reaction(identifiers=[identifier])
    root = ET.fromstring(convert_cml.reactions_to_cml([reaction]))  # noqa: S314
    assert convert_cml.cml_to_reactions(root) == [reaction]


def test_round_trip_from_cml(tmp_path):
    first = convert_cml.cml_to_dataset(_write(tmp_path, SUZUKI_CML))
    exported = _write(tmp_path, convert_cml.dataset_to_cml(first), "exported.cml")
    second = convert_cml.cml_to_dataset(exported)
    assert second == first


def test_export_document_shape():
    exported = convert_cml.reactions_to_cml([_round_trip_reaction()], title="T")
    assert exported.startswith('<?xml version="1.0" encoding="UTF-8"?>\n<reactionList')
    root = ET.fromstring(exported)  # noqa: S314
    assert root.tag == f"{CML}reactionList"
    (reaction,) = root.findall(f"{CML}reaction")
    assert reaction.get("id") == "ord-0123456789abcdef0123456789abcdef"
    (reactant,) = reaction.findall(f"{CML}reactantList/{CML}reactant")
    assert reactant.get("title") == "ethanol"
    assert reactant.get("role") == "reactant"
    (amount,) = reactant.findall(f"{CML}amount")
    assert amount.get("units") == "unit:mmol"
    assert amount.text == "2.5"
    (solution,) = reaction.findall(f"{CML}substanceList/{CML}substanceList")
    assert solution.get("type") == "solution"
    assert solution.get("title") == "oxidant solution"
    scalars = {
        scalar.get("dictRef"): (
            scalar.text,
            scalar.get("units"),
            scalar.get("errorValue"),
        )
        for scalar in reaction.iter(f"{CML}scalar")
    }
    assert scalars == {
        "cmlDict:temperature": ("25.0", "nonSi:degreesC", "1.0"),
        "cmlDict:pressure": ("1.0", "nonSi:atm", None),
        "cmlDict:ph": ("7.5", None, None),
        "cmlDict:time": ("3.0", "nonSi:hr", None),
    }
    (product,) = reaction.findall(f"{CML}productList/{CML}product")
    assert product.get("state") == "liquid"
    assert product.find(f"{CML}molecule/{CML}atomArray") is not None


@pytest.mark.parametrize(
    ("message_type", "units"),
    [
        (message_type, units)
        for message_type, table in convert_cml._EXPORT_UNITS.items()
        for units in table
    ],
)
def test_round_trip_units(message_type, units, caplog):
    message = message_type(value=2.5, units=units)
    reaction = reaction_pb2.Reaction()
    if message_type in (reaction_pb2.Mass, reaction_pb2.Moles, reaction_pb2.Volume):
        compound = reaction.inputs["A"].components.add(
            identifiers=[{"type": "NAME", "value": "A"}], reaction_role="REACTANT"
        )
        getattr(compound.amount, message_type.__name__.lower()).CopyFrom(message)
    elif message_type is reaction_pb2.Temperature:
        reaction.conditions.temperature.setpoint.CopyFrom(message)
    elif message_type is reaction_pb2.Pressure:
        reaction.conditions.pressure.setpoint.CopyFrom(message)
    else:
        reaction.outcomes.add().reaction_time.CopyFrom(message)
    root = ET.fromstring(convert_cml.reactions_to_cml([reaction]))  # noqa: S314
    assert convert_cml.cml_to_reactions(root) == [reaction]
    assert not caplog.records


def test_export_orders_inputs_by_addition_order_then_key():
    reaction = reaction_pb2.Reaction()
    for key in ("f", "e", "d", "c", "b", "a"):
        reaction.inputs[key].components.add(
            identifiers=[{"type": "NAME", "value": key}], reaction_role="REAGENT"
        )
    reaction.inputs["f"].addition_order = 1
    reaction.inputs["d"].addition_order = 1
    root = ET.fromstring(convert_cml.reactions_to_cml([reaction]))  # noqa: S314
    titles = [element.get("title") for element in root.iter(f"{CML}substance")]
    assert titles == ["a", "b", "c", "e", "d", "f"]


def test_export_atom_arrays_read_back():
    reaction = reaction_pb2.Reaction()
    reaction.inputs["phenol"].components.add(
        identifiers=[{"type": "SMILES", "value": "Oc1ccccc1"}],
        reaction_role="REACTANT",
    )
    root = ET.fromstring(convert_cml.reactions_to_cml([reaction]))  # noqa: S314
    for molecule in root.iter(f"{CML}molecule"):
        for identifier in molecule.findall(f"{CML}identifier"):
            molecule.remove(identifier)
    (reimported,) = convert_cml.cml_to_reactions(root)
    (identifier,) = _input_compound(reimported, "phenol").identifiers
    assert identifier.type == reaction_pb2.CompoundIdentifier.SMILES
    assert identifier.value == "Oc1ccccc1"


def test_export_logs_what_cml_cannot_hold(caplog):
    reaction = _round_trip_reaction()
    reaction.inputs["ethanol"].addition_order = 1
    reaction.inputs["ethanol"].components.add(
        identifiers=[{"type": "NAME", "value": "acid"}],
        reaction_role="REAGENT",
    )
    reaction.inputs["ethanol"].components[0].amount.moles.precision = 0.1
    reaction.inputs["unspecified"].components.add(
        identifiers=[{"type": "NAME", "value": "thing"}],
        texture={"type": "POWDER"},
    )
    reaction.conditions.temperature.control.type = (
        reaction_pb2.TemperatureConditions.TemperatureControl.OIL_BATH
    )
    reaction.conditions.stirring.type = reaction_pb2.StirringConditions.STIR_BAR
    reaction.outcomes[0].products[0].measurements.add(
        type="PURITY", percentage={"value": 99}
    )
    reaction.outcomes[0].products[0].is_desired_product = True
    reaction.outcomes.add()
    reaction.workups.add(type="FILTRATION")
    reaction.provenance.doi = "10.1000/example"
    reaction_type = reaction.identifiers[1]
    assert reaction_type.type == reaction_pb2.ReactionIdentifier.REACTION_TYPE
    reaction_type.details = "named reaction"
    reaction_type.is_mapped = True
    reaction.inputs["ethanol"].components[0].identifiers[0].details = "trivial name"
    exported = convert_cml.reactions_to_cml([reaction])
    (message,) = [
        record.getMessage()
        for record in caplog.records
        if "not exported" in record.getMessage()
    ]
    items = {
        re.sub(r" \(x\d+\)$", "", item)
        for item in message.split(": ", 2)[2].split("; ")
    }
    assert items == {
        "conditions.stirring",
        "conditions.temperature.control",
        "identifiers.details",
        "identifiers.is_mapped",
        "inputs.addition_order",
        "inputs.components.amount.moles.precision",
        "inputs.components.identifiers.details",
        "inputs.components.texture",
        "inputs['ethanol'] grouping (2 components written apart)",
        "outcomes.products.is_desired_product",
        "outcomes.products.measurements (PURITY)",
        "outcomes[1:] (1 later outcomes)",
        "provenance",
        "workups",
    }
    root = ET.fromstring(exported)  # noqa: S314
    (unspecified,) = [
        element
        for element in root.iter(f"{CML}substance")
        if element.get("title") == "unspecified"
    ]
    assert unspecified.get("role") is None


def test_export_dataset_fields_cml_cannot_hold(caplog):
    convert_cml.dataset_to_cml(dataset_pb2.Dataset(dataset_id="ord_dataset-1"))
    assert "Dataset dataset_id is not exported to CML." in caplog.text


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def test_cli_import_validates(tmp_path, caplog):
    args = convert_cml.parse_args(
        [
            "import",
            "--input",
            str(_write(tmp_path, SUZUKI_CML)),
            "--output",
            str(tmp_path / "out.pbtxt"),
        ]
    )
    with pytest.raises(SystemExit, match=r"^1$"):
        convert_cml.main(args)
    assert "Validation failed (use --no-validate to write anyway)" in caplog.text
    assert not (tmp_path / "out.pbtxt").exists()


def test_cli_import_with_provenance_passes_validation(tmp_path):
    output = tmp_path / "out.pbtxt"
    args = convert_cml.parse_args(
        [
            "import",
            "--input",
            str(_write(tmp_path, SUZUKI_CML)),
            "--output",
            str(output),
            "--person-name",
            "Ada Lovelace",
            "--email",
            "ada@example.com",
            "--created-date",
            "2024-01-15",
        ]
    )
    convert_cml.main(args)
    dataset = message_helpers.load_message(output, dataset_pb2.Dataset)
    assert len(dataset.reactions) == 1


def test_cli_import_no_validate(tmp_path):
    output = tmp_path / "out.pb"
    args = convert_cml.parse_args(
        [
            "import",
            "--input",
            str(USPTO_EXCERPT),
            "--output",
            str(output),
            "--no-validate",
        ]
    )
    convert_cml.main(args)
    dataset = message_helpers.load_message(output, dataset_pb2.Dataset)
    assert len(dataset.reactions) == 2


def test_cli_export(tmp_path):
    dataset_path = tmp_path / "dataset.pbtxt"
    message_helpers.save_message(
        dataset_pb2.Dataset(name="oxidations", reactions=[_round_trip_reaction()]),
        dataset_path,
    )
    output = tmp_path / "out.cml"
    args = convert_cml.parse_args(
        ["export", "--input", str(dataset_path), "--output", str(output)]
    )
    convert_cml.main(args)
    root = ET.parse(output).getroot()  # noqa: S314
    assert root.get("title") == "oxidations"
    assert len(root.findall(f"{CML}reaction")) == 1


def test_cli_export_keeps_the_previous_file_when_a_write_fails(
    tmp_path, fail_writes_partway
):
    dataset_path = tmp_path / "dataset.pbtxt"
    message_helpers.save_message(
        dataset_pb2.Dataset(reactions=[_round_trip_reaction()]), dataset_path
    )
    output = tmp_path / "out.cml"
    output.write_text("previous", encoding="utf-8")
    args = convert_cml.parse_args(
        ["export", "--input", str(dataset_path), "--output", str(output)]
    )
    fail_writes_partway()
    with pytest.raises(OSError, match=r"^disk full$"):
        convert_cml.main(args)
    assert output.read_text(encoding="utf-8") == "previous"
    assert sorted(tmp_path.iterdir()) == [dataset_path, output]


def test_cli_requires_a_command():
    with pytest.raises(SystemExit, match=r"^2$"):
        convert_cml.parse_args([])

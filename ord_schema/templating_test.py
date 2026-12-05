# Copyright 2020 Open Reaction Database Project Authors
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
"""Tests for ord_schema.templating."""

import pathlib

import pandas as pd
import pytest
from google.protobuf import text_format
from rdkit import Chem

from ord_schema import templating, validations
from ord_schema.proto import dataset_pb2, reaction_pb2


@pytest.fixture
def valid_reaction() -> reaction_pb2.Reaction:
    message = reaction_pb2.Reaction()
    dummy_input = message.inputs["in"]
    outcome = message.outcomes.add()
    component = dummy_input.components.add()
    component.identifiers.add(type="SMILES", value="CCO")
    component.is_limiting = True
    component.amount.mass.value = 1
    component.amount.mass.units = reaction_pb2.Mass.GRAM
    outcome.conversion.value = 75
    outcome.conversion.precision = 99
    message.provenance.record_created.time.value = "2023-07-01"
    message.provenance.record_created.person.name = "test"
    message.provenance.record_created.person.email = "test@example.com"
    return message


def test_valid_templating(valid_reaction):
    template_string = text_format.MessageToString(valid_reaction)
    template_string = template_string.replace('value: "CCO"', 'value: "$smiles$"')
    template_string = template_string.replace("value: 75", "value: $conversion$")
    df = pd.DataFrame.from_dict(
        {"$smiles$": ["CCO", "CCCO", "CCCCO"], "$conversion$": [75, 50, 30]}
    )
    dataset = templating.generate_dataset(
        name="test", description="test", template_string=template_string, df=df
    )
    expected_reactions = []
    for smiles, conversion in zip(["CCO", "CCCO", "CCCCO"], [75, 50, 30], strict=True):
        reaction = reaction_pb2.Reaction()
        reaction.CopyFrom(valid_reaction)
        reaction.inputs["in"].components[0].identifiers[0].value = smiles
        reaction.outcomes[0].conversion.value = conversion
        expected_reactions.append(reaction)
    expected_dataset = dataset_pb2.Dataset(
        name="test", description="test", reactions=expected_reactions
    )
    assert dataset == expected_dataset

    # Test without "$" in column names
    df = pd.DataFrame.from_dict(
        {"smiles": ["CCO", "CCCO", "CCCCO"], "conversion": [75, 50, 30]}
    )
    dataset = templating.generate_dataset(
        name="test", description="test", template_string=template_string, df=df
    )
    assert dataset == expected_dataset


def test_valid_templating_escapes(valid_reaction):
    smiles = ["CCO", "CCCO", "CCCCO"]
    mols = [Chem.MolFromSmiles(this_smiles) for this_smiles in smiles]
    molblocks = [Chem.MolToMolBlock(mol) for mol in mols]
    valid_reaction.inputs["in"].components[0].identifiers.add(
        type="MOLBLOCK", value="$molblock$"
    )
    template_string = text_format.MessageToString(valid_reaction)
    df = pd.DataFrame.from_dict({"molblock": molblocks})
    dataset = templating.generate_dataset(
        name="test", description="test", template_string=template_string, df=df
    )
    expected_reactions = []
    for molblock in molblocks:
        reaction = reaction_pb2.Reaction()
        reaction.CopyFrom(valid_reaction)
        reaction.inputs["in"].components[0].identifiers[1].value = molblock
        expected_reactions.append(reaction)
    expected_dataset = dataset_pb2.Dataset(
        name="test", description="test", reactions=expected_reactions
    )
    assert dataset == expected_dataset


def test_valid_templating_names_with_primes_and_quotes(valid_reaction):
    names = ["N,N'-dimethylformamide", "2,2'-bipyridine", '1,1\'-binaphthyl "racemic"']
    valid_reaction.inputs["in"].components[0].identifiers.add(
        type="NAME", value="$chemical_name$"
    )
    template_string = text_format.MessageToString(valid_reaction)
    df = pd.DataFrame.from_dict({"chemical_name": names})
    dataset = templating.generate_dataset(
        name="test", description="test", template_string=template_string, df=df
    )
    assert [
        rxn.inputs["in"].components[0].identifiers[1].value for rxn in dataset.reactions
    ] == names


def _generate_with_missing_optional(reaction, missing=float("nan")):
    optional = reaction.inputs["optional"].components.add()
    optional.identifiers.add(type="SMILES", value="$opt_smiles$")
    optional.amount.mass.value = 1.0
    optional.amount.mass.units = reaction_pb2.Mass.GRAM
    return templating.generate_dataset(
        name="test",
        description="test",
        template_string=text_format.MessageToString(reaction),
        df=pd.DataFrame({"opt_smiles": [missing, "C"]}),
        validate=False,
    )


@pytest.mark.parametrize("missing", ["", "  "])
def test_blank_strings_count_as_missing(valid_reaction, missing):
    dataset = _generate_with_missing_optional(valid_reaction, missing)
    assert "optional" not in dataset.reactions[0].inputs
    assert "optional" in dataset.reactions[1].inputs


def test_missing_values_preserve_unmeasured_inputs(valid_reaction):
    catalyst = valid_reaction.inputs["catalyst"].components.add()
    catalyst.identifiers.add(type="SMILES", value="[Pd]")
    catalyst.reaction_role = reaction_pb2.ReactionRole.CATALYST
    catalyst.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CATALYTIC
    dataset = _generate_with_missing_optional(valid_reaction)
    assert "optional" not in dataset.reactions[0].inputs
    assert "catalyst" in dataset.reactions[0].inputs
    assert "optional" in dataset.reactions[1].inputs


def test_missing_values_preserve_crude_inputs(valid_reaction):
    valid_reaction.inputs["crude"].crude_components.add(
        reaction_id="ord-step1", has_derived_amount=True
    )
    dataset = _generate_with_missing_optional(valid_reaction)
    assert "optional" not in dataset.reactions[0].inputs
    assert "crude" in dataset.reactions[0].inputs
    assert "optional" in dataset.reactions[1].inputs


def test_input_composition_warnings_do_not_block_enumeration(valid_reaction):
    amine = valid_reaction.inputs["amine"].components.add()
    amine.identifiers.add(type="SMILES", value="$amine$")
    amine.amount.mass.value = 1
    amine.amount.mass.units = reaction_pb2.Mass.GRAM
    dataset = templating.generate_dataset(
        name="test",
        description="test",
        template_string=text_format.MessageToString(valid_reaction),
        df=pd.DataFrame({"amine": ["CCN", "CCCN"]}),
        validate=True,
    )
    assert len(dataset.reactions) == 2
    for reaction in dataset.reactions:
        output = validations.validate_message(reaction, raise_on_error=False)
        assert output.errors == []
        assert len(output.warnings) == 1
        assert "Each reaction input holds a single component" in output.warnings[0]


@pytest.mark.parametrize("suffix", [".csv", ".xlsx"])
def test_load_spreadsheet(suffix, tmp_path):
    df = pd.DataFrame.from_dict(
        {"smiles": ["CCO", "CCCO", "CCCCO"], "conversion": [75, 50, 30]}
    )
    filename = (tmp_path / f"test{suffix}").as_posix()
    if suffix == ".csv":
        df.to_csv(filename, index=False)
    else:
        df.to_excel(filename, index=False)
    pd.testing.assert_frame_equal(templating.load_spreadsheet(filename), df)


def test_invalid_templating(valid_reaction):
    template_string = text_format.MessageToString(valid_reaction)
    template_string = template_string.replace('value: "CCO"', 'value: "$my_smiles$"')
    template_string = template_string.replace("precision: 99", "precision: $precision$")
    df = pd.DataFrame.from_dict(
        {"$my_smiles$": ["CCO", "CCCO", "CCCCO"], "$precision$": [75, 50, -5]}
    )
    expected_reactions = []
    for smiles, precision in zip(["CCO", "CCCO", "CCCCO"], [75, 50, -5], strict=True):
        reaction = reaction_pb2.Reaction()
        reaction.CopyFrom(valid_reaction)
        reaction.inputs["in"].components[0].identifiers[0].value = smiles
        reaction.outcomes[0].conversion.precision = precision
        expected_reactions.append(reaction)
    expected_dataset = dataset_pb2.Dataset(
        name="test", description="test", reactions=expected_reactions
    )
    with pytest.raises(ValueError, match="Enumerated Reaction is not valid"):
        templating.generate_dataset(
            name="test", description="test", template_string=template_string, df=df
        )
    dataset = templating.generate_dataset(
        name="test",
        description="test",
        template_string=template_string,
        df=df,
        validate=False,
    )
    assert dataset == expected_dataset


def test_bad_placeholders(valid_reaction):
    template_string = text_format.MessageToString(valid_reaction)
    template_string = template_string.replace('value: "CCO"', 'value: "$my_smiles$"')
    template_string = template_string.replace("value: 75", "value: $conversion$")
    df = pd.DataFrame.from_dict({"$my_smiles$": ["CCO", "CCCO", "CCCCO"]})
    with pytest.raises(ValueError, match=r"\$conversion\$ not found"):
        templating.generate_dataset(
            name="test", description="test", template_string=template_string, df=df
        )


def test_missing_values(tmp_path):
    # Build a template reaction.
    reaction = reaction_pb2.Reaction()
    reaction.provenance.record_created.time.value = "2023-07-01"
    reaction.provenance.record_created.person.name = "test"
    reaction.provenance.record_created.person.email = "test@example.com"
    input1 = reaction.inputs["one"]
    input1_component1 = input1.components.add()
    input1_component1.identifiers.add(value="CCO", type="SMILES")
    input1_component1.amount.mass.value = 1.2
    input1_component1.amount.mass.units = reaction_pb2.Mass.GRAM
    input1_component2 = input1.components.add()
    input1_component2.is_limiting = True
    input1_component2.identifiers.add(value="c1ccccc1", type="SMILES")
    input1_component2.amount.volume.value = 3.4
    input1_component2.amount.volume.units = reaction_pb2.Volume.LITER
    input2 = reaction.inputs["two"]
    input2_component1 = input2.components.add()
    input2_component1.identifiers.add(value="COO", type="SMILES")
    input2_component1.amount.mass.value = 5.6
    input2_component1.amount.mass.units = reaction_pb2.Mass.GRAM
    outcome = reaction.outcomes.add()
    outcome.conversion.value = 75
    template_string = text_format.MessageToString(reaction)
    template_string = template_string.replace('value: "CCO"', 'value: "$smiles$"')
    template_string = template_string.replace("value: 5.6", "value: $mass$")
    # Build a spreadsheet and test for proper edits.
    filename = (tmp_path / "missing.csv").as_posix()
    with pathlib.Path(filename).open("w", encoding="utf-8") as f:
        f.write("smiles,mass\n")
        f.write("CN,\n")  # Missing mass.
        f.write(",1.5\n")  # Missing SMILES.
    df = pd.read_csv(filename)
    dataset = templating.generate_dataset(
        name="test", description="test", template_string=template_string, df=df
    )
    expected_dataset = dataset_pb2.Dataset(name="test", description="test")
    reaction1 = expected_dataset.reactions.add()
    reaction1.CopyFrom(reaction)
    reaction1.inputs["one"].components[0].identifiers[0].value = "CN"
    del reaction1.inputs["two"]  # No components after amount removal.
    reaction2 = expected_dataset.reactions.add()
    reaction2.CopyFrom(reaction)
    del reaction2.inputs["one"].components[0]  # No indentifiers.
    reaction2.inputs["two"].components[0].amount.mass.value = 1.5
    assert dataset == expected_dataset


def test_example_submission_is_current():
    """The checked-in Nielsen example still templates and validates.

    Nothing else reads ``examples/submissions``, so its template drifted several
    schema generations behind before anyone noticed: a reaction identifier typed
    ``NAME``, quantities set directly on ``Compound`` rather than through ``amount``,
    ``Vessel.type`` and ``StirringConditions`` as nested messages, a singular
    ``workup``, and products carrying ``compound_yield`` instead of ``measurements``.
    Templating it here fails the moment the schema moves out from under it again.
    """
    example = (
        pathlib.Path(__file__).resolve().parents[1]
        / "examples"
        / "submissions"
        / "2_Nielsen_Deoxyfluorination_Screen"
    )
    dataset = templating.generate_dataset(
        name="Deoxyfluorination screen",
        description="Reactions from Figure 1 of DOI: 10.1021/jacs.8b01523",
        template_string=(example / "reaction.pbtxt").read_text(),
        df=pd.read_csv(example / "nielsen_fig1.csv"),
        validate=True,
    )
    expected = text_format.Parse(
        (example / "nielsen_fig1_dataset.pbtxt").read_text(), dataset_pb2.Dataset()
    )
    assert dataset == expected


@pytest.fixture
def kinetics_reaction(valid_reaction) -> reaction_pb2.Reaction:
    """A valid reaction with a temperature setpoint and one outcome."""
    valid_reaction.conditions.temperature.setpoint.value = 60
    valid_reaction.conditions.temperature.setpoint.units = (
        reaction_pb2.Temperature.CELSIUS
    )
    return valid_reaction


_OUTCOME_TEMPLATE = """
reaction_time: $time$
analyses { key: "lc" value { type: LC } }
products {
  identifiers { type: SMILES value: "CC=O" }
  measurements { analysis_key: "lc" type: YIELD percentage { value: $aldehyde$ } }
}
products {
  identifiers { type: SMILES value: "CC(=O)O" }
  measurements { analysis_key: "lc" type: YIELD percentage { value: $acid$ } }
}
"""


def _outcome(time: str, aldehyde: str, acid: str) -> reaction_pb2.ReactionOutcome:
    return text_format.Parse(
        f"""
        reaction_time {{ {time} }}
        analyses {{ key: "lc" value {{ type: LC }} }}
        products {{
          identifiers {{ type: SMILES value: "CC=O" }}
          measurements {{ analysis_key: "lc" type: YIELD {aldehyde} }}
        }}
        products {{
          identifiers {{ type: SMILES value: "CC(=O)O" }}
          measurements {{ analysis_key: "lc" type: YIELD {acid} }}
        }}
        """,
        reaction_pb2.ReactionOutcome(),
    )


def test_add_submessages_outcomes(kinetics_reaction):
    df = pd.DataFrame(
        {
            "time": ["5 min", "10±0.5 min", "1.5 h"],
            "aldehyde": [12.5, 30.0, 61.0],
            "$acid$": [0.0, 2.5, 8.0],
        }
    )
    reaction = templating.add_submessages(
        kinetics_reaction, "outcomes", _OUTCOME_TEMPLATE, df
    )
    expected = reaction_pb2.Reaction()
    expected.CopyFrom(kinetics_reaction)
    expected.outcomes.extend(
        [
            _outcome(
                "value: 5 units: MINUTE",
                "percentage { value: 12.5 }",
                "percentage { value: 0 }",
            ),
            _outcome(
                "value: 10 precision: 0.5 units: MINUTE",
                "percentage { value: 30 }",
                "percentage { value: 2.5 }",
            ),
            _outcome(
                "value: 1.5 units: HOUR",
                "percentage { value: 61 }",
                "percentage { value: 8 }",
            ),
        ]
    )
    assert reaction == expected
    validations.validate_message(reaction, raise_on_error=True)


def test_add_submessages_appends_to_a_copy(kinetics_reaction):
    original = reaction_pb2.Reaction()
    original.CopyFrom(kinetics_reaction)
    df = pd.DataFrame({"time": ["5 min"], "aldehyde": [12.5], "acid": [0.0]})
    reaction = templating.add_submessages(
        kinetics_reaction, "outcomes", _OUTCOME_TEMPLATE, df
    )
    assert kinetics_reaction == original
    assert len(reaction.outcomes) == 2
    assert reaction.outcomes[0] == original.outcomes[0]
    assert reaction.outcomes[1].reaction_time == reaction_pb2.Time(
        value=5, units=reaction_pb2.Time.MINUTE
    )


def test_add_submessages_null_removes_the_innermost_repeated_element(
    kinetics_reaction,
):
    template = (
        _OUTCOME_TEMPLATE
        + """
analyses {
  key: "trace"
  value { type: LC data { key: "csv" value { url: "$trace$" } } }
}
"""
    )
    df = pd.DataFrame(
        {
            "time": ["5 min", "10 min"],
            "aldehyde": [12.5, 30.0],
            "acid": [None, 2.5],
            "trace": ["https://example.com/5.csv", None],
        }
    )
    reaction = templating.add_submessages(kinetics_reaction, "outcomes", template, df)
    _, first, second = reaction.outcomes
    # The null acid yield takes its measurement with it; the product stays.
    assert len(first.products) == 2
    assert not first.products[1].measurements
    assert len(second.products[1].measurements) == 1
    # The null URL takes its Data entry with it; the analysis stays.
    assert first.analyses["trace"].data["csv"].url == "https://example.com/5.csv"
    assert "csv" not in second.analyses["trace"].data
    assert second.analyses["trace"].type == reaction_pb2.Analysis.LC


def test_add_submessages_observations(kinetics_reaction):
    template = """
    time { value: $minutes$ units: MINUTE }
    comment: "$comment$"
    image { url: "$image$" format: "png" }
    """
    df = pd.DataFrame(
        {
            "minutes": [0, 30],
            # A quoted placeholder keeps a cell that looks like a value with units.
            "comment": ['pale "yellow"', "5 min"],
            "image": ["https://example.com/0.png", float("nan")],
        }
    )
    reaction = templating.add_submessages(
        kinetics_reaction, "observations", template, df
    )
    assert list(reaction.observations) == [
        reaction_pb2.ReactionObservation(
            time=reaction_pb2.Time(value=0, units=reaction_pb2.Time.MINUTE),
            comment='pale "yellow"',
            image=reaction_pb2.Data(url="https://example.com/0.png", format="png"),
        ),
        # A null with no repeated field around it clears the top-level field.
        reaction_pb2.ReactionObservation(
            time=reaction_pb2.Time(value=30, units=reaction_pb2.Time.MINUTE),
            comment="5 min",
        ),
    ]


def test_add_submessages_temperature_measurements(kinetics_reaction):
    template = """
    type: THERMOCOUPLE_INTERNAL
    time: $time$
    temperature: $temperature$
    """
    # U+2212 MINUS SIGN reads as a hyphen.
    df = pd.DataFrame(
        {"time": ["0 s", "30 s"], "temperature": ["\u22125 °C", "58.5 °C"]}
    )
    reaction = templating.add_submessages(
        kinetics_reaction, "conditions.temperature.measurements", template, df
    )
    conditions = reaction.conditions.temperature
    assert conditions.setpoint == kinetics_reaction.conditions.temperature.setpoint
    measurement_type = reaction_pb2.TemperatureConditions.TemperatureMeasurement
    assert list(conditions.measurements) == [
        measurement_type(
            type=measurement_type.THERMOCOUPLE_INTERNAL,
            time=reaction_pb2.Time(value=0, units=reaction_pb2.Time.SECOND),
            temperature=reaction_pb2.Temperature(
                value=-5, units=reaction_pb2.Temperature.CELSIUS
            ),
        ),
        measurement_type(
            type=measurement_type.THERMOCOUPLE_INTERNAL,
            time=reaction_pb2.Time(value=30, units=reaction_pb2.Time.SECOND),
            temperature=reaction_pb2.Temperature(
                value=58.5, units=reaction_pb2.Temperature.CELSIUS
            ),
        ),
    ]


def test_add_submessages_pressure_measurements(kinetics_reaction):
    template = """
    type: $type$
    details: "$details$"
    time: $time$
    pressure { value: $bar$ units: BAR }
    """
    df = pd.DataFrame(
        {
            "type": ["PRESSURE_TRANSDUCER", "CUSTOM"],
            "details": ["", "manometer"],
            "time": ["1 h", "2 h"],
            "bar": [2.5, 2.25],
        }
    )
    reaction = templating.add_submessages(
        kinetics_reaction, "conditions.pressure.measurements", template, df
    )
    measurement_type = reaction_pb2.PressureConditions.PressureMeasurement
    assert list(reaction.conditions.pressure.measurements) == [
        measurement_type(
            type=measurement_type.PRESSURE_TRANSDUCER,
            time=reaction_pb2.Time(value=1, units=reaction_pb2.Time.HOUR),
            pressure=reaction_pb2.Pressure(value=2.5, units=reaction_pb2.Pressure.BAR),
        ),
        measurement_type(
            type=measurement_type.CUSTOM,
            details="manometer",
            time=reaction_pb2.Time(value=2, units=reaction_pb2.Time.HOUR),
            pressure=reaction_pb2.Pressure(value=2.25, units=reaction_pb2.Pressure.BAR),
        ),
    ]


def test_generate_submessages_fills_any_message_type():
    template = """
    identifiers { type: SMILES value: "$smiles$" }
    measurements { type: AREA float_value { value: $area$ } }
    """
    df = pd.DataFrame({"smiles": ["CC=O", "CC(=O)O"], "area": [1200.5, 88]})
    products = templating.generate_submessages(
        template, reaction_pb2.ProductCompound, df
    )
    assert [product.identifiers[0].value for product in products] == [
        "CC=O",
        "CC(=O)O",
    ]
    assert [product.measurements[0].float_value.value for product in products] == [
        1200.5,
        88,
    ]


@pytest.mark.parametrize("blank", [None, "", "  "])
def test_generate_submessages_blank_strings_count_as_null(blank):
    template = 'comment: "seen" image { url: "$image$" format: "png" }'
    df = pd.DataFrame({"image": ["https://example.com/0.png", blank]})
    observations = templating.generate_submessages(
        template, reaction_pb2.ReactionObservation, df
    )
    assert observations[0].image.url == "https://example.com/0.png"
    assert observations[1] == reaction_pb2.ReactionObservation(comment="seen")


def test_generate_submessages_keeps_numeric_strings_as_numbers():
    # A column mixing numbers and text is read as strings.
    df = pd.DataFrame({"value": ["5", "1e2"]})
    times = templating.generate_submessages(
        "value: $value$ units: MINUTE", reaction_pb2.Time, df
    )
    assert [time.value for time in times] == [5, 100]


def test_generate_dataset_reads_values_with_units(valid_reaction):
    valid_reaction.outcomes[0].reaction_time.value = 1
    template_string = text_format.MessageToString(valid_reaction)
    template_string = template_string.replace(
        "reaction_time {\n    value: 1.0\n  }", "reaction_time: $time$"
    )
    assert "$time$" in template_string
    dataset = templating.generate_dataset(
        name="test",
        description="test",
        template_string=template_string,
        df=pd.DataFrame({"time": ["2 h", "30 min"]}),
    )
    assert [reaction.outcomes[0].reaction_time for reaction in dataset.reactions] == [
        reaction_pb2.Time(value=2, units=reaction_pb2.Time.HOUR),
        reaction_pb2.Time(value=30, units=reaction_pb2.Time.MINUTE),
    ]


@pytest.mark.parametrize(
    ("time", "match"),
    [
        ("5 furlongs", r"Row 1: \$time\$: cannot read '5 furlongs'.*unrecognized"),
        ("1-2 h", r"Row 1: \$time\$: cannot read '1-2 h'.*range"),
        ("5 m", r"Row 1: \$time\$: cannot read '5 m'.*forbidden"),
        # Temperature units are not Time units.
        ("25 °C", r"Row 1: Failed to parse ReactionOutcome.*CELSIUS"),
        # A whole united message needs units.
        ("5", r"Row 1: Failed to parse ReactionOutcome"),
    ],
)
def test_add_submessages_bad_values_with_units(kinetics_reaction, time, match):
    df = pd.DataFrame(
        {"time": ["5 min", time], "aldehyde": [12.5, 30.0], "acid": [0.0, 2.5]}
    )
    with pytest.raises(ValueError, match=match):
        templating.add_submessages(kinetics_reaction, "outcomes", _OUTCOME_TEMPLATE, df)


def test_add_submessages_null_enum(kinetics_reaction):
    template = "type: $type$ time { value: 1 units: HOUR }"
    df = pd.DataFrame({"type": ["PRESSURE_TRANSDUCER", None]})
    with pytest.raises(ValueError, match="Row 1: Failed to parse PressureMeasurement"):
        templating.add_submessages(
            kinetics_reaction, "conditions.pressure.measurements", template, df
        )


def test_add_submessages_missing_column(kinetics_reaction):
    df = pd.DataFrame({"time": ["5 min"], "aldehyde": [12.5]})
    with pytest.raises(ValueError, match=r"Placeholder \$acid\$ not found"):
        templating.add_submessages(kinetics_reaction, "outcomes", _OUTCOME_TEMPLATE, df)


@pytest.mark.parametrize(
    ("field_path", "match"),
    [
        ("outcome", "^'outcome' is not a repeated message field of ord.Reaction$"),
        ("reaction_id", "'reaction_id' is not a repeated message field"),
        ("conditions", "'conditions' is not a repeated message field"),
        ("inputs", "'inputs' is not a repeated message field"),
        ("outcomes.products", "'outcomes' is not a singular message field of ord.R"),
        ("conditions.temperature.setpoint", "'setpoint' is not a repeated message"),
        ("conditions.stirring.measurements", "'measurements' is not a repeated"),
        ("", "^'' is not a repeated message field of ord.Reaction$"),
    ],
)
def test_add_submessages_bad_field_path(kinetics_reaction, field_path, match):
    df = pd.DataFrame({"time": ["5 min"]})
    with pytest.raises(ValueError, match=match):
        templating.add_submessages(
            kinetics_reaction, field_path, "time: $time$", df, validate=False
        )


def test_add_submessages_validation(kinetics_reaction):
    template = (
        "reaction_time { value: $minutes$ units: MINUTE } conversion { value: 5 }"
    )
    df = pd.DataFrame({"minutes": [5, -5]})
    with pytest.raises(
        ValueError,
        match=r"Reaction with templated outcomes is not valid: .*outcomes\[2\]"
        r"\.reaction_time: Field value of message Time must be non-negative",
    ):
        templating.add_submessages(kinetics_reaction, "outcomes", template, df)
    reaction = templating.add_submessages(
        kinetics_reaction, "outcomes", template, df, validate=False
    )
    assert reaction.outcomes[2].reaction_time.value == -5

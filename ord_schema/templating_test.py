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


def _generate_with_missing_optional(reaction):
    optional = reaction.inputs["optional"].components.add()
    optional.identifiers.add(type="SMILES", value="$opt_smiles$")
    optional.amount.mass.value = 1.0
    optional.amount.mass.units = reaction_pb2.Mass.GRAM
    return templating.generate_dataset(
        name="test",
        description="test",
        template_string=text_format.MessageToString(reaction),
        df=pd.DataFrame({"opt_smiles": [float("nan"), "C"]}),
        validate=False,
    )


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
    with pathlib.Path(filename).open("w") as f:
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

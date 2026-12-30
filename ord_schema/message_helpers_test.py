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
"""Tests for ord_schema.message_helpers."""

import pathlib
from types import SimpleNamespace
from typing import cast

import pandas as pd
import pytest
from google.protobuf import json_format, text_format
from google.protobuf.descriptor import FieldDescriptor
from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ord_schema import message_helpers
from ord_schema.proto import reaction_pb2, test_pb2

_BENZENE_MOLBLOCK = """241
  -OEChem-07232015262D

 12 12  0     0  0  0  0  0  0999 V2000
    2.8660    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7320    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7320   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660    1.6200    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.4631    0.8100    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.2690    0.8100    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.4631   -0.8100    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.2690   -0.8100    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660   -1.6200    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0  0  0  0
  1  3  1  0  0  0  0
  1  7  1  0  0  0  0
  2  4  1  0  0  0  0
  2  8  1  0  0  0  0
  3  5  2  0  0  0  0
  3  9  1  0  0  0  0
  4  6  2  0  0  0  0
  4 10  1  0  0  0  0
  5  6  1  0  0  0  0
  5 11  1  0  0  0  0
  6 12  1  0  0  0  0
M  END"""


def test_structural_identifier_types():
    """Both public spellings mirror _COMPOUND_IDENTIFIER_LOADERS exactly."""
    assert {
        "SMILES",
        "CXSMILES",
        "INCHI",
        "MOLBLOCK",
    } == message_helpers.STRUCTURAL_IDENTIFIER_TYPE_NAMES
    assert (
        set(message_helpers._COMPOUND_IDENTIFIER_LOADERS)
        == message_helpers.STRUCTURAL_IDENTIFIER_TYPES
    )
    assert {
        reaction_pb2.CompoundIdentifier.CompoundIdentifierType.Name(identifier_type)
        for identifier_type in message_helpers.STRUCTURAL_IDENTIFIER_TYPES
    } == message_helpers.STRUCTURAL_IDENTIFIER_TYPE_NAMES


class TestMessageHelpers:
    @pytest.mark.parametrize(
        ("filename", "expected"),
        [
            ("ord-1234567890", "data/12/ord-1234567890"),
            ("test/ord-foo.pbtxt", "data/fo/ord-foo.pbtxt"),
            ("ord_dataset-f00.pbtxt", "data/f0/ord_dataset-f00.pbtxt"),
            ("ord_data-123456foo7.jpg", "data/12/ord_data-123456foo7.jpg"),
        ],
    )
    def test_id_filename(self, filename, expected):
        assert message_helpers.id_filename(filename) == expected

    @pytest.mark.parametrize(
        ("filename", "match"),
        [
            ("notord-1234567890", "ord"),  # Wrong prefix.
            ("ord-..foo", "alphanumeric"),  # Shard "..", traversal attempt.
            ("ord-.foo", "alphanumeric"),  # Shard ".f", non-alphanumeric.
        ],
    )
    def test_id_filename_rejects_unsafe(self, filename, match):
        with pytest.raises(ValueError, match=match):
            message_helpers.id_filename(filename)

    @pytest.mark.parametrize(
        ("value", "identifier_type", "expected"),
        [
            ("c1ccccc1", "SMILES", "c1ccccc1"),
            ("InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "INCHI", "c1ccccc1"),
            (_BENZENE_MOLBLOCK, "MOLBLOCK", "c1ccccc1"),
        ],
    )
    def test_smiles_from_compound(self, value, identifier_type, expected):
        compound = reaction_pb2.Compound()
        compound.identifiers.add(value=value, type=identifier_type)
        assert message_helpers.smiles_from_compound(compound) == expected

    @pytest.mark.parametrize(
        ("value", "identifier_type", "expected"),
        [
            ("c1ccccc1", "SMILES", "c1ccccc1"),
            ("InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "INCHI", "c1ccccc1"),
            (_BENZENE_MOLBLOCK, "MOLBLOCK", "c1ccccc1"),
        ],
    )
    def test_mol_from_compound(self, value, identifier_type, expected):
        compound = reaction_pb2.Compound()
        compound.identifiers.add(value=value, type=identifier_type)
        mol = message_helpers.mol_from_compound(compound)
        assert Chem.MolToSmiles(mol) == expected
        mol, identifier = message_helpers.mol_from_compound(
            compound, return_identifier=True
        )
        assert Chem.MolToSmiles(mol) == expected
        assert identifier == compound.identifiers[0]

    @pytest.mark.parametrize(
        ("value", "identifier_type"),
        [("invalid_smiles", "SMILES"), ("invalid_inchi", "INCHI")],
    )
    def test_mol_from_compound_failures(self, value, identifier_type):
        compound = reaction_pb2.Compound()
        compound.identifiers.add(value=value, type=identifier_type)
        with pytest.raises(ValueError, match="no valid structural identifier"):
            message_helpers.mol_from_compound(compound)

    def test_get_product_yield(self):
        product = reaction_pb2.ProductCompound()
        assert message_helpers.get_product_yield(product) is None
        product.measurements.add(type="YIELD", percentage={"value": 23})
        assert message_helpers.get_product_yield(product) == 23

    def test_check_compound_identifiers(self):
        compound = reaction_pb2.Compound()
        compound.identifiers.add(value="c1ccccc1", type="SMILES")
        message_helpers.check_compound_identifiers(compound)
        compound.identifiers.add(
            value="InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", type="INCHI"
        )
        message_helpers.check_compound_identifiers(compound)
        compound.identifiers.add(value="c1ccc(O)cc1", type="SMILES")
        with pytest.raises(ValueError, match="inconsistent"):
            message_helpers.check_compound_identifiers(compound)

    def test_get_reaction_smiles(self):
        reaction = reaction_pb2.Reaction()
        reactant1 = reaction.inputs["reactant1"]
        reactant1.components.add(reaction_role="REACTANT").identifiers.add(
            value="c1ccccc1", type="SMILES"
        )
        reactant1.components.add(reaction_role="SOLVENT").identifiers.add(
            value="N", type="SMILES"
        )
        reactant1.components.add(reaction_role="WORKUP").identifiers.add(
            value="O", type="SMILES"
        )
        # A reaction with no products is an error to RDKit, not merely incomplete.
        with pytest.raises(ValueError, match="contains errors"):
            message_helpers.get_reaction_smiles(reaction, generate_if_missing=True)
        reactant2 = reaction.inputs["reactant2"]
        reactant2.components.add(reaction_role="REACTANT").identifiers.add(
            value="Cc1ccccc1", type="SMILES"
        )
        reactant2.components.add(reaction_role="SOLVENT").identifiers.add(
            value="N", type="SMILES"
        )
        reaction.outcomes.add().products.add().identifiers.add(
            value="O=C=O", type="SMILES"
        )
        assert (
            message_helpers.get_reaction_smiles(reaction, generate_if_missing=True)
            == "Cc1ccccc1.c1ccccc1>N>O=C=O"
        )
        reaction.outcomes.add().products.add(reaction_role="PRODUCT").identifiers.add(
            value="O=CC=O", type="SMILES"
        )
        assert (
            message_helpers.get_reaction_smiles(
                reaction, generate_if_missing=True, allow_unspecified_roles=False
            )
            == "Cc1ccccc1.c1ccccc1>N>O=CC=O"
        )

    def test_get_reaction_smiles_failure(self):
        reaction = reaction_pb2.Reaction()
        reactant = reaction.inputs["reactant"]
        component = reactant.components.add(reaction_role="REACTANT")
        component.identifiers.add(value="benzene", type="NAME")
        with pytest.raises(ValueError, match="no valid reactants or products"):
            message_helpers.get_reaction_smiles(reaction, generate_if_missing=True)
        component.identifiers.add(value="c1ccccc1", type="SMILES")
        with pytest.raises(ValueError, match="must contain at least one"):
            message_helpers.get_reaction_smiles(
                reaction, generate_if_missing=True, allow_incomplete=False
            )
        reaction.outcomes.add().products.add(reaction_role="PRODUCT").identifiers.add(
            value="invalid", type="SMILES"
        )
        with pytest.raises(ValueError, match="no readable structure"):
            message_helpers.get_reaction_smiles(
                reaction, generate_if_missing=True, allow_incomplete=False
            )

    def test_reaction_from_smiles(self):
        reaction_smiles = "[C:1].N>O>F.Cl"
        expected = reaction_pb2.Reaction()
        expected.identifiers.add(value=reaction_smiles, type="REACTION_SMILES")
        this_input = expected.inputs["from_reaction_smiles"]
        c_component = this_input.components.add()
        c_component.identifiers.add(
            value="C", type="SMILES", details="Extracted from reaction SMILES"
        )
        c_component.reaction_role = reaction_pb2.ReactionRole.REACTANT
        c_component.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CUSTOM
        c_component.amount.unmeasured.details = "Extracted from reaction SMILES"
        n_component = this_input.components.add()
        n_component.identifiers.add(
            value="N", type="SMILES", details="Extracted from reaction SMILES"
        )
        n_component.reaction_role = reaction_pb2.ReactionRole.REACTANT
        n_component.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CUSTOM
        n_component.amount.unmeasured.details = "Extracted from reaction SMILES"
        o_component = this_input.components.add()
        o_component.identifiers.add(
            value="O", type="SMILES", details="Extracted from reaction SMILES"
        )
        o_component.reaction_role = reaction_pb2.ReactionRole.REAGENT
        o_component.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CUSTOM
        o_component.amount.unmeasured.details = "Extracted from reaction SMILES"
        outcome = expected.outcomes.add()
        f_component = outcome.products.add()
        f_component.identifiers.add(
            value="F", type="SMILES", details="Extracted from reaction SMILES"
        )
        f_component.reaction_role = reaction_pb2.ReactionRole.PRODUCT
        cl_component = outcome.products.add()
        cl_component.identifiers.add(
            value="Cl", type="SMILES", details="Extracted from reaction SMILES"
        )
        cl_component.reaction_role = reaction_pb2.ReactionRole.PRODUCT
        assert message_helpers.reaction_from_smiles(reaction_smiles) == expected

    @pytest.mark.parametrize(
        ("doi", "expected"),
        [
            ("https://dx.doi.org/10.1021/acscatal.0c02247", "10.1021/acscatal.0c02247"),
            ("10.1038/s41467-023-42446-5", "10.1038/s41467-023-42446-5"),
            ("10.1038/foo/bar", "10.1038/foo"),
            ("10.1038/foo/bar/", "10.1038/foo"),
            (
                "10.1016/S0022-328X(00)99569-X",
                "10.1016/S0022-328X(00)99569-X",
            ),
            (
                "10.1016/0040-4039(94)88229-0",
                "10.1016/0040-4039(94)88229-0",
            ),
            (
                "https://doi.org/10.1016/S0040-4039(00)80843-6",
                "10.1016/S0040-4039(00)80843-6",
            ),
            (
                "(doi:10.1038/s41586-020-2649-2)",
                "10.1038/s41586-020-2649-2",
            ),
            (
                "(10.1016/S0022-328X(00)99569-X)",
                "10.1016/S0022-328X(00)99569-X",
            ),
            ("10.1234/example)", "10.1234/example)"),
            (
                "https://doi.org/10.26434/chemrxiv.15001213/v1",
                "10.26434/chemrxiv.15001213/v1",
            ),
            (
                "(doi:10.21203/rs.3.rs-4001833/v2)",
                "10.21203/rs.3.rs-4001833/v2",
            ),
            (
                "10.26434/chemrxiv.15001213/v1/full",
                "10.26434/chemrxiv.15001213/v1",
            ),
            ("10.21203/RS.3.RS-4001833/v2", "10.21203/RS.3.RS-4001833/v2"),
            ("10.21203/rs.3.rs-4001833/V2", "10.21203/rs.3.rs-4001833/V2"),
            ("See doi:10.21203/rs.3.rs-4001833/v2.", "10.21203/rs.3.rs-4001833/v2"),
            ("10.21203/rs.2.9685/v3", "10.21203/rs.2.9685/v3"),
            ("10.26434/CHEMRXIV.15001213/V1", "10.26434/CHEMRXIV.15001213/V1"),
            (
                "https://chemrxiv.org/doi/full/10.26434/chemrxiv-2025-q36bp/v2",
                "10.26434/chemrxiv-2025-q36bp/v2",
            ),
            ("10.26434/chemrxiv-2022-w08rh/v4", "10.26434/chemrxiv-2022-w08rh/v4"),
            ("10.21203/rs.3.rs-4001833/v2.pdf", "10.21203/rs.3.rs-4001833"),
            ("10.1038/foo/v1", "10.1038/foo"),
            (
                "10.1007/978-3-032-16719-4_11",
                "10.1007/978-3-032-16719-4_11",
            ),
            ("10.1021/cmv038i009_2076082", "10.1021/cmv038i009_2076082"),
        ],
    )
    def test_parse_doi(self, doi, expected):
        assert message_helpers.parse_doi(doi) == expected


class TestIsRepeated:
    @pytest.mark.parametrize(
        ("message_type", "field_name", "expected"),
        [
            (test_pb2.RepeatedNested, "children", True),
            (test_pb2.RepeatedScalar, "values", True),
            (test_pb2.MapNested, "children", True),
            (test_pb2.Nested, "child", False),
            (test_pb2.Scalar, "int32_value", False),
            (test_pb2.Scalar, "float_value", False),
        ],
    )
    def test_descriptor(self, message_type, field_name, expected):
        field = message_type.DESCRIPTOR.fields_by_name[field_name]
        assert message_helpers.is_repeated(field) is expected

    @pytest.mark.parametrize(
        ("message_type", "field_name", "expected"),
        [
            (test_pb2.RepeatedScalar, "values", True),
            (test_pb2.Scalar, "int32_value", False),
        ],
    )
    def test_does_not_read_label(self, message_type, field_name, expected):
        # The warning filter cannot prove this on upb: it returns the label value
        # with the error still set, which Python 3.11 and 3.12 can drop.
        field = message_type.DESCRIPTOR.fields_by_name[field_name]
        if not hasattr(field, "is_repeated"):
            pytest.skip("FieldDescriptor.is_repeated arrives in protobuf 6.31")

        class NoLabel:
            def __getattr__(self, name):
                if name == "label":
                    raise AssertionError("read FieldDescriptor.label")
                return getattr(field, name)

        assert message_helpers.is_repeated(cast(FieldDescriptor, NoLabel())) is expected

    @pytest.mark.parametrize(
        ("label", "expected"),
        [
            (FieldDescriptor.LABEL_REPEATED, True),
            (FieldDescriptor.LABEL_OPTIONAL, False),
        ],
    )
    def test_label_fallback(self, label, expected):
        # Runtimes before protobuf 6.31 have no is_repeated attribute.
        field = cast(FieldDescriptor, SimpleNamespace(label=label))
        assert message_helpers.is_repeated(field) is expected


@pytest.mark.parametrize(
    ("message", "expected"),
    [
        (test_pb2.Scalar(), []),
        (test_pb2.Scalar(int32_value=0), []),
        (test_pb2.Scalar(float_value=0), ["float_value"]),
        (
            test_pb2.Scalar(int32_value=1, string_value="a"),
            ["int32_value", "string_value"],
        ),
        (test_pb2.RepeatedScalar(values=[1, 2]), ["values", "values"]),
        (test_pb2.Nested(child=test_pb2.Nested.Child()), []),
        (test_pb2.Nested(child=test_pb2.Nested.Child(value=1)), ["child.value"]),
        (
            test_pb2.RepeatedNested(
                children=[
                    test_pb2.RepeatedNested.Child(value=1),
                    test_pb2.RepeatedNested.Child(),
                    test_pb2.RepeatedNested.Child(value=2),
                ]
            ),
            ["children.value", "children.value"],
        ),
        (test_pb2.Map(values={"a": 1, "b": 2}), ["values", "values"]),
        (
            test_pb2.MapNested(
                children={
                    "a": test_pb2.MapNested.Child(value=1),
                    "b": test_pb2.MapNested.Child(),
                }
            ),
            ["children.value"],
        ),
    ],
)
def test_set_field_paths(message, expected):
    assert sorted(message_helpers.set_field_paths(message)) == expected


def test_set_field_paths_prefix():
    message = test_pb2.Nested(child=test_pb2.Nested.Child(value=1))
    assert list(message_helpers.set_field_paths(message, "outer.")) == [
        "outer.child.value"
    ]


class TestFindSubmessages:
    def test_scalar(self):
        message = test_pb2.Scalar(int32_value=5, float_value=6.7)
        assert len(message_helpers.find_submessages(message, test_pb2.Scalar)) == 0
        with pytest.raises(TypeError, match="must be a Protocol Buffer"):
            message_helpers.find_submessages(message, float)

    def test_nested(self):
        message = test_pb2.Nested()
        assert (
            len(message_helpers.find_submessages(message, test_pb2.Nested.Child)) == 0
        )
        message.child.value = 5.6
        submessages = message_helpers.find_submessages(message, test_pb2.Nested.Child)
        assert len(submessages) == 1
        # Show that the returned submessages work as references.
        submessages[0].value = 7.8
        assert round(abs(message.child.value - 7.8), 4) == 0

    def test_repeated_nested(self):
        message = test_pb2.RepeatedNested()
        message.children.add().value = 1.2
        message.children.add().value = 3.4
        assert (
            len(
                message_helpers.find_submessages(message, test_pb2.RepeatedNested.Child)
            )
            == 2
        )

    def test_repeated_within_repeated(self):
        message = reaction_pb2.Reaction()
        message.outcomes.add().products.add().measurements.add(type="YIELD")
        submessages = message_helpers.find_submessages(
            message, reaction_pb2.ProductMeasurement
        )
        assert len(submessages) == 1

    def test_map_nested(self):
        message = test_pb2.MapNested()
        message.children["one"].value = 1.2
        message.children["two"].value = 3.4
        assert (
            len(message_helpers.find_submessages(message, test_pb2.MapNested.Child))
            == 2
        )

    def test_compounds(self):
        message = reaction_pb2.Reaction()
        message.inputs["test"].components.add().identifiers.add(
            type="NAME", value="aspirin"
        )
        assert (
            len(message_helpers.find_submessages(message, reaction_pb2.Compound)) == 1
        )


class TestBuildData:
    def test_build_data(self, tmp_path):
        data = b"test data"
        filename = (tmp_path / "test.data").as_posix()
        with pathlib.Path(filename).open("wb") as f:
            f.write(data)
        message = message_helpers.build_data(filename, description="binary data")
        assert message.bytes_value == data
        assert message.description == "binary data"
        assert message.format == "data"

    def test_bad_filename(self):
        with pytest.raises(ValueError, match="cannot deduce the file format"):
            message_helpers.build_data("testdata", "no description")


class TestBuildCompound:
    def test_smiles_and_name(self):
        compound = message_helpers.build_compound(smiles="c1ccccc1", name="benzene")
        expected = reaction_pb2.Compound(
            identifiers=[
                reaction_pb2.CompoundIdentifier(value="c1ccccc1", type="SMILES"),
                reaction_pb2.CompoundIdentifier(value="benzene", type="NAME"),
            ]
        )
        assert compound == expected

    def test_cxsmiles_is_recorded_as_cxsmiles(self):
        compound = message_helpers.build_compound(smiles="C[C@H](N)O |&1:1|")
        assert compound.identifiers[0].type == reaction_pb2.CompoundIdentifier.CXSMILES
        assert compound.identifiers[0].value == "C[C@H](N)O |&1:1|"

    def test_unmeasured_amount(self):
        compound = message_helpers.build_compound(smiles="CCO", amount="catalytic")
        expected = reaction_pb2.Compound(
            identifiers=[
                reaction_pb2.CompoundIdentifier(value="CCO", type="SMILES"),
            ],
            amount={"unmeasured": {"type": "CATALYTIC"}},
        )
        assert compound == expected

    @pytest.mark.parametrize(
        ("amount", "expected"),
        [
            ("1.2 g", reaction_pb2.Mass(value=1.2, units="GRAM")),
            ("3.4 mol", reaction_pb2.Moles(value=3.4, units="MOLE")),
            ("5.6 mL", reaction_pb2.Volume(value=5.6, units="MILLILITER")),
        ],
    )
    def test_amount(self, amount, expected):
        compound = message_helpers.build_compound(amount=amount)
        assert getattr(compound.amount, compound.amount.WhichOneof("kind")) == expected

    @pytest.mark.parametrize("amount", ["1.2", "-3.4 g"])
    def test_bad_amount(self, amount):
        with pytest.raises((KeyError, ValueError)):
            message_helpers.build_compound(amount=amount)

    def test_role(self):
        compound = message_helpers.build_compound(role="solvent")
        assert compound.reaction_role == reaction_pb2.ReactionRole.SOLVENT

    def test_bad_role(self):
        with pytest.raises(KeyError, match="not a supported type"):
            message_helpers.build_compound(role="flavorant")

    def test_is_limiting(self):
        assert message_helpers.build_compound(is_limiting=True).is_limiting
        assert not message_helpers.build_compound(is_limiting=False).is_limiting
        assert not message_helpers.build_compound().HasField("is_limiting")

    @pytest.mark.parametrize(
        ("prep", "details", "expected"),
        [
            ("dried", None, reaction_pb2.CompoundPreparation(type="DRIED")),
            (
                "dried",
                "in the fire of the sun",
                reaction_pb2.CompoundPreparation(
                    type="DRIED", details="in the fire of the sun"
                ),
            ),
            (
                "custom",
                "threw it on the ground",
                reaction_pb2.CompoundPreparation(
                    type="CUSTOM", details="threw it on the ground"
                ),
            ),
        ],
    )
    def test_prep(self, prep, details, expected):
        compound = message_helpers.build_compound(prep=prep, prep_details=details)
        assert compound.preparations[0] == expected

    def test_bad_prep(self):
        with pytest.raises(KeyError, match="not a supported type"):
            message_helpers.build_compound(prep="shaken")

    def test_prep_details_without_prep(self):
        with pytest.raises(ValueError, match="prep must be provided"):
            message_helpers.build_compound(prep_details="rinsed gently")

    def test_custom_prep_without_details(self):
        with pytest.raises(ValueError, match="prep_details must be provided"):
            message_helpers.build_compound(prep="custom")

    def test_vendor(self):
        assert message_helpers.build_compound(vendor="Sally").source.vendor == "Sally"


class TestSetSoluteMoles:
    def test_set_solute_moles_should_fail(self):
        solute = message_helpers.build_compound(name="Solute")
        solvent = message_helpers.build_compound(name="Solvent")
        with pytest.raises(ValueError, match="defined volume"):
            message_helpers.set_solute_moles(solute, [solvent], "10 mM")

        solute = message_helpers.build_compound(name="Solute", amount="1 mol")
        solvent = message_helpers.build_compound(name="Solvent", amount="1 L")
        with pytest.raises(ValueError, match="overwrite"):
            message_helpers.set_solute_moles(solute, [solvent], "10 mM")

    def test_set_solute_moles(self):
        solute = message_helpers.build_compound(name="Solute")
        solvent2 = message_helpers.build_compound(name="Solvent", amount="100 mL")
        message_helpers.set_solute_moles(solute, [solvent2], "1 molar")
        assert solute.amount.moles == reaction_pb2.Moles(units="MILLIMOLE", value=100)
        solvent3 = message_helpers.build_compound(name="Solvent", amount="75 uL")
        message_helpers.set_solute_moles(solute, [solvent3], "3 mM", overwrite=True)
        assert solute.amount.moles.units == reaction_pb2.Moles.NANOMOLE
        assert round(abs(solute.amount.moles.value - 225), 4) == 0
        solvent4 = message_helpers.build_compound(name="Solvent", amount="0.2 uL")
        message_helpers.set_solute_moles(solute, [solvent4], "30 mM", overwrite=True)
        assert solute.amount.moles == reaction_pb2.Moles(units="NANOMOLE", value=6)
        solvent5 = message_helpers.build_compound(name="Solvent", amount="0.8 uL")
        message_helpers.set_solute_moles(
            solute, [solvent4, solvent5], "30 mM", overwrite=True
        )
        assert solute.amount.moles == reaction_pb2.Moles(units="NANOMOLE", value=30)


class TestCompoundIdentifiers:
    def test_identifier_setters(self):
        compound = reaction_pb2.Compound()
        identifier = message_helpers.set_compound_name(compound, "water")
        assert identifier == reaction_pb2.CompoundIdentifier(type="NAME", value="water")
        assert compound.identifiers[0] == reaction_pb2.CompoundIdentifier(
            type="NAME", value="water"
        )
        message_helpers.set_compound_smiles(compound, "O")
        assert compound.identifiers[1] == reaction_pb2.CompoundIdentifier(
            type="SMILES", value="O"
        )
        identifier = message_helpers.set_compound_name(compound, "ice")
        assert identifier == reaction_pb2.CompoundIdentifier(type="NAME", value="ice")
        assert compound.identifiers[0] == reaction_pb2.CompoundIdentifier(
            type="NAME", value="ice"
        )
        compound = reaction_pb2.Compound()
        _ = message_helpers.set_compound_molblock(compound, _BENZENE_MOLBLOCK)
        assert compound.identifiers[0].value == _BENZENE_MOLBLOCK

    def test_identifier_getters(self):
        compound = reaction_pb2.Compound()
        compound.identifiers.add(type="NAME", value="water")
        assert message_helpers.get_compound_name(compound) == "water"
        assert message_helpers.get_compound_smiles(compound) is None
        compound.identifiers.add(type="SMILES", value="O")
        assert message_helpers.get_compound_smiles(compound) == "O"
        assert message_helpers.smiles_from_compound(compound) == "O"
        compound = reaction_pb2.Compound()
        compound.identifiers.add(type="MOLBLOCK", value=_BENZENE_MOLBLOCK)
        assert message_helpers.get_compound_molblock(compound) == _BENZENE_MOLBLOCK
        assert message_helpers.molblock_from_compound(compound) == _BENZENE_MOLBLOCK


class TestSetDativeBonds:
    def test_has_transition_metal(self):
        assert not message_helpers.has_transition_metal(Chem.MolFromSmiles("P"))
        assert message_helpers.has_transition_metal(Chem.MolFromSmiles("Cl[Pd]Cl"))

    def test_set_dative_bonds(self):
        mol = Chem.MolFromSmiles("[PH3][Pd](Cl)(Cl)[NH3]", sanitize=False)
        dative_mol = message_helpers.set_dative_bonds(mol, from_atoms=("N", "P"))
        bond_types = {
            frozenset(
                [bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol()]
            ): bond.GetBondType()
            for bond in dative_mol.GetBonds()
        }
        assert bond_types[frozenset(["N", "Pd"])] == Chem.BondType.DATIVE
        assert bond_types[frozenset(["P", "Pd"])] == Chem.BondType.DATIVE

    @pytest.mark.parametrize(
        ("smiles", "donor"),
        [
            ("Cl[Pd]1P(C)(C)[Pd](Cl)P(C)(C)1", "P"),
            # Unsanitized, the N stays 4-valent until its second Pd bond is converted.
            ("Cl[Pd]1N(C)(C)[Pd](Cl)N(C)(C)1", "N"),
        ],
    )
    def test_set_dative_bonds_bridging_ligand(self, smiles, donor):
        # Each bridging donor keeps one covalent bond to Pd and donates to the other.
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        dative_mol = message_helpers.set_dative_bonds(mol)
        for atom in dative_mol.GetAtoms():
            if atom.GetSymbol() == donor:
                assert sorted(
                    bond.GetBondType()
                    for bond in atom.GetBonds()
                    if bond.GetOtherAtom(atom).GetSymbol() == "Pd"
                ) == [Chem.BondType.SINGLE, Chem.BondType.DATIVE]

    def test_set_dative_bonds_carbon_bridging_two_metals(self):
        mol = Chem.MolFromSmiles("[Pd][C]([Pd])N")
        dative_mol = message_helpers.set_dative_bonds(mol, from_atoms=("C",))
        for atom in dative_mol.GetAtoms():
            atom.GetValence(Chem.ValenceType.EXPLICIT)  # Raises if the cache is stale.


_ROUND_TRIP_SUFFIXES = [
    ".pbtxt",
    ".pb",
    ".json",
    ".pbtxt.gz",
    ".pb.gz",
    ".json.gz",
    ".txtpb",
    ".binpb",
    ".txtpb.gz",
    ".binpb.gz",
]


class TestLoadAndSaveMessage:
    @pytest.fixture
    def messages(self) -> list:
        return [
            test_pb2.Scalar(int32_value=3, float_value=4.5),
            test_pb2.RepeatedScalar(values=[1.2, 3.4]),
            test_pb2.Enum(value="FIRST"),
            test_pb2.RepeatedEnum(values=["FIRST", "SECOND"]),
            test_pb2.Nested(child=test_pb2.Nested.Child(value=1.2)),
        ]

    @pytest.mark.parametrize("suffix", _ROUND_TRIP_SUFFIXES)
    def test_round_trip(self, suffix, messages, tmp_path):
        for i, message in enumerate(messages):
            filename = (tmp_path / f"message_{i}{suffix}").as_posix()
            message_helpers.save_message(message, filename)
            assert message == message_helpers.load_message(filename, type(message))

    @pytest.mark.parametrize("suffix", _ROUND_TRIP_SUFFIXES)
    def test_round_trip_path_input(self, suffix, messages, tmp_path):
        """save_message/load_message accept pathlib.Path, not just str."""
        for i, message in enumerate(messages):
            path = tmp_path / f"message_{i}{suffix}"
            message_helpers.save_message(message, path)
            assert message == message_helpers.load_message(path, type(message))

    def test_gzip_reproducibility(self, messages, tmp_path):
        # save_message pins the gzip header mtime, so repeated writes of the same
        # message are byte-identical regardless of wall-clock time between them.
        filename = (tmp_path / "test.pb.gz").as_posix()
        for message in messages:
            message_helpers.save_message(message, filename)
            with pathlib.Path(filename).open("rb") as f:
                value = f.read()
            message_helpers.save_message(message, filename)
            with pathlib.Path(filename).open("rb") as f:
                assert f.read() == value

    def test_pbtxt_round_trip_non_ascii_string(self, tmp_path):
        """protobuf 5+ MessageToBytes() defaults to ASCII and raises on unicode."""
        message = test_pb2.Scalar(string_value="β")
        path = (tmp_path / "unicode.pbtxt").as_posix()
        message_helpers.save_message(message, path)
        assert message == message_helpers.load_message(path, test_pb2.Scalar)

    def test_bad_binary(self, tmp_path):
        path = tmp_path / "message.pb"
        message = test_pb2.RepeatedScalar(values=[1.2, 3.4])
        path.write_bytes(message.SerializeToString())
        # NOTE(kearnes): The decoder is not perfect; for example, it will
        # not be able to distinguish from a message with the same tags and
        # types (e.g. test_pb2.Scalar and test_pb2.RepeatedScalar).
        with pytest.raises(ValueError, match="parsing"):
            message_helpers.load_message(path.as_posix(), test_pb2.Nested)

    def test_bad_json(self, tmp_path):
        path = tmp_path / "message.json"
        message = test_pb2.RepeatedScalar(values=[1.2, 3.4])
        path.write_text(json_format.MessageToJson(message), encoding="utf-8")
        with pytest.raises(ValueError, match='no field named "values"'):
            message_helpers.load_message(path.as_posix(), test_pb2.Nested)

    def test_bad_pbtxt(self, tmp_path):
        path = tmp_path / "message.pbtxt"
        message = test_pb2.RepeatedScalar(values=[1.2, 3.4])
        path.write_text(text_format.MessageToString(message), encoding="utf-8")
        with pytest.raises(ValueError, match='no field named "values"'):
            message_helpers.load_message(path.as_posix(), test_pb2.Nested)

    def test_load_message_parquet_points_to_load_dataset(self):
        """load_message rejects a Parquet dataset and names the dataset-level loader."""
        with pytest.raises(ValueError, match="load_dataset"):
            message_helpers.load_message("dataset.parquet", test_pb2.Scalar)

    def test_bad_suffix(self):
        message = test_pb2.RepeatedScalar(values=[1.2, 3.4])
        with pytest.raises(ValueError, match="not a valid MessageFormat"):
            message_helpers.save_message(message, "test.proto")

    @pytest.mark.parametrize(
        "suffix",
        [
            ".pbtxt",
            ".pb",
            ".json",
            ".pb.gz",
            ".txtpb",
            ".binpb",
            ".binpb.gz",
            ".txtpb.gz",
        ],
    )
    def test_save_message_is_atomic_on_failure(self, suffix, tmp_path, monkeypatch):
        """A crash mid-write must not leave a partial file (or .tmp) at the target."""
        message = test_pb2.Scalar(int32_value=3)
        dest = (tmp_path / f"crashy{suffix}").as_posix()
        # Pre-existing destination must survive a failed overwrite.
        with pathlib.Path(dest).open("wb") as f:
            f.write(b"original-bytes")

        def boom(*_, **__):
            raise RuntimeError("simulated mid-write failure")

        # Patch every encoder so the format-specific branch raises after the
        # temp file has been opened.
        monkeypatch.setattr(json_format, "MessageToJson", boom)
        monkeypatch.setattr(text_format, "MessageToString", boom)
        monkeypatch.setattr(message.__class__, "SerializeToString", boom)

        with pytest.raises(RuntimeError, match="simulated mid-write failure"):
            message_helpers.save_message(message, dest)
        with pathlib.Path(dest).open("rb") as f:
            assert f.read() == b"original-bytes"
        assert not pathlib.Path(dest + ".tmp").exists()


class TestCreateMessage:
    @pytest.mark.parametrize(
        ("message_name", "expected_class"),
        [
            ("Reaction", reaction_pb2.Reaction),
            ("Temperature", reaction_pb2.Temperature),
            (
                "TemperatureConditions.TemperatureMeasurement",
                reaction_pb2.TemperatureConditions.TemperatureMeasurement,
            ),
        ],
    )
    def test_valid_messages(self, message_name, expected_class):
        message = message_helpers.create_message(message_name)
        assert isinstance(message, expected_class)

    @pytest.mark.parametrize("message_name", ["reaction", "aosdifjasdf"])
    def test_invalid_messages(self, message_name):
        with pytest.raises(ValueError, match="Cannot resolve"):
            message_helpers.create_message(message_name)


class TestMessagesToDataFrame:
    @pytest.mark.parametrize(
        ("message", "expected"),
        [
            (
                test_pb2.Scalar(int32_value=3, float_value=4.5),
                {"int32_value": 3, "float_value": 4.5},
            ),
            (
                test_pb2.Scalar(int32_value=0, float_value=0.0, bool_value=False),
                {"float_value": 0.0, "bool_value": False},
            ),
            (
                test_pb2.RepeatedScalar(values=[1.2, 3.4]),
                {"values[0]": 1.2, "values[1]": 3.4},
            ),
            (test_pb2.Enum(value="FIRST"), {"value": "FIRST"}),
            (
                test_pb2.RepeatedEnum(values=["FIRST", "SECOND"]),
                {"values[0]": "FIRST", "values[1]": "SECOND"},
            ),
            (
                test_pb2.Nested(child=test_pb2.Nested.Child(value=1.2)),
                {"child.value": 1.2},
            ),
            (
                test_pb2.RepeatedNested(
                    children=[
                        test_pb2.RepeatedNested.Child(value=1.2),
                        test_pb2.RepeatedNested.Child(value=3.4),
                    ]
                ),
                {"children[0].value": 1.2, "children[1].value": 3.4},
            ),
            (
                test_pb2.Map(values={"a": 1.2, "b": 3.4}),
                {'values["a"]': 1.2, 'values["b"]': 3.4},
            ),
            (
                test_pb2.MapNested(
                    children={
                        "a": test_pb2.MapNested.Child(value=1.2),
                        "b": test_pb2.MapNested.Child(value=3.4),
                    }
                ),
                {'children["a"].value': 1.2, 'children["b"].value': 3.4},
            ),
        ],
    )
    def test_message_to_row(self, message, expected):
        row = message_helpers.message_to_row(message)
        pd.testing.assert_frame_equal(
            pd.DataFrame([row]), pd.DataFrame([expected]), check_like=True
        )

    def test_messages_to_dataframe(self):
        reaction1 = reaction_pb2.Reaction()
        input_test = reaction1.inputs["test"]
        outcome = reaction1.outcomes.add()
        component = input_test.components.add()
        component.identifiers.add(type="SMILES", value="CCO")
        component.is_limiting = True
        component.amount.mass.value = 1.2
        component.amount.mass.units = reaction_pb2.Mass.GRAM
        outcome.conversion.value = 3.4
        outcome.conversion.precision = 5.6
        reaction2 = reaction_pb2.Reaction()
        input_test = reaction2.inputs["test"]
        outcome = reaction2.outcomes.add()
        component = input_test.components.add()
        component.identifiers.add(type="SMILES", value="CCC")
        component.is_limiting = False
        component.amount.mass.value = 7.8
        component.amount.mass.units = reaction_pb2.Mass.GRAM
        outcome.conversion.value = 9.1
        outcome.conversion.precision = 2.3
        expected = pd.DataFrame(
            {
                'inputs["test"].components[0].identifiers[0].type': "SMILES",
                'inputs["test"].components[0].identifiers[0].value': ["CCO", "CCC"],
                'inputs["test"].components[0].is_limiting': [True, False],
                'inputs["test"].components[0].amount.mass.value': [1.2, 7.8],
                'inputs["test"].components[0].amount.mass.units': "GRAM",
                "outcomes[0].conversion.value": [3.4, 9.1],
                "outcomes[0].conversion.precision": [5.6, 2.3],
            }
        )
        pd.testing.assert_frame_equal(
            message_helpers.messages_to_dataframe([reaction1, reaction2]),
            expected,
            check_like=True,
        )
        # Drop constant columns and test again with drop_constant_columns=True.
        del expected['inputs["test"].components[0].identifiers[0].type']
        del expected['inputs["test"].components[0].amount.mass.units']
        pd.testing.assert_frame_equal(
            message_helpers.messages_to_dataframe(
                [reaction1, reaction2], drop_constant_columns=True
            ),
            expected,
            check_like=True,
        )

    def test_messages_to_dataframe_ignore_missing(self):
        reaction1 = reaction_pb2.Reaction()
        reaction1.outcomes.add().conversion.value = 3.4
        reaction1.notes.is_heterogeneous = True
        reaction2 = reaction_pb2.Reaction()
        reaction2.outcomes.add().conversion.value = 9.1
        # A column that only some reactions set is varying by default.
        pd.testing.assert_frame_equal(
            message_helpers.messages_to_dataframe(
                [reaction1, reaction2], drop_constant_columns=True
            ),
            pd.DataFrame(
                {
                    "outcomes[0].conversion.value": [3.4, 9.1],
                    "notes.is_heterogeneous": [True, float("nan")],
                }
            ),
            check_like=True,
        )
        pd.testing.assert_frame_equal(
            message_helpers.messages_to_dataframe(
                [reaction1, reaction2], drop_constant_columns=True, ignore_missing=True
            ),
            pd.DataFrame({"outcomes[0].conversion.value": [3.4, 9.1]}),
        )

    def test_messages_to_dataframe_min_constant_fraction(self):
        reactions = []
        for value in [1.0, 1.0, 1.0, 2.0]:
            reaction = reaction_pb2.Reaction()
            reaction.outcomes.add().conversion.value = value
            reactions.append(reaction)
        assert list(
            message_helpers.messages_to_dataframe(
                reactions, drop_constant_columns=True, min_constant_fraction=0.8
            ).columns
        ) == ["outcomes[0].conversion.value"]
        assert message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, min_constant_fraction=0.75
        ).columns.empty

    @pytest.mark.parametrize(
        "options", [{"ignore_missing": True}, {"min_constant_fraction": 0.9}]
    )
    def test_messages_to_dataframe_options_need_drop(self, options):
        with pytest.raises(ValueError, match="require drop_constant_columns"):
            message_helpers.messages_to_dataframe([reaction_pb2.Reaction()], **options)


class TestSplitConstantColumns:
    @pytest.fixture
    def df(self) -> pd.DataFrame:
        nan = float("nan")
        return pd.DataFrame(
            {
                "varying": ["a", "b", "c", "d"],
                "constant": ["a", "a", "a", "a"],
                "partly_set": ["a", "a", "a", None],
                "mostly_one": [1.0, 1.0, 1.0, 2.0],
                "mostly_missing": [nan, nan, nan, 2.0],
                "never_set": [nan, nan, nan, nan],
            }
        )

    def test_default(self, df):
        varying, constants = message_helpers.split_constant_columns(df)
        assert list(varying.columns) == [
            "varying",
            "partly_set",
            "mostly_one",
            "mostly_missing",
        ]
        assert list(constants) == ["constant", "never_set"]
        assert constants["constant"] == "a"
        assert pd.isna(constants["never_set"])
        # The default matches a count of unique values, missing included.
        assert list(constants) == [
            column for column in df.columns if len(df[column].unique()) == 1
        ]
        pd.testing.assert_frame_equal(varying, df[list(varying.columns)])

    def test_ignore_missing(self, df):
        varying, constants = message_helpers.split_constant_columns(
            df, ignore_missing=True
        )
        assert list(varying.columns) == ["varying", "mostly_one"]
        assert list(constants) == [
            "constant",
            "partly_set",
            "mostly_missing",
            "never_set",
        ]
        assert constants["partly_set"] == "a"
        assert constants["mostly_missing"] == 2.0
        assert pd.isna(constants["never_set"])

    def test_min_constant_fraction(self, df):
        varying, constants = message_helpers.split_constant_columns(
            df, min_constant_fraction=0.75
        )
        assert list(varying.columns) == ["varying"]
        assert constants["partly_set"] == "a"
        assert constants["mostly_one"] == 1.0
        # Missing is the most common value of this column.
        assert pd.isna(constants["mostly_missing"])
        varying, _ = message_helpers.split_constant_columns(
            df, min_constant_fraction=0.8
        )
        assert list(varying.columns) == [
            "varying",
            "partly_set",
            "mostly_one",
            "mostly_missing",
        ]

    def test_min_constant_fraction_ignore_missing(self):
        df = pd.DataFrame({"column": ["a", "a", "a", "b", None, None]})
        # Missing values are left out of the fraction as well as the values.
        _, constants = message_helpers.split_constant_columns(
            df, ignore_missing=True, min_constant_fraction=0.75
        )
        assert constants == {"column": "a"}
        _, constants = message_helpers.split_constant_columns(
            df, min_constant_fraction=0.75
        )
        assert not constants

    def test_no_rows(self):
        df = pd.DataFrame({"column": pd.Series([], dtype=object)})
        for ignore_missing in (False, True):
            varying, constants = message_helpers.split_constant_columns(
                df, ignore_missing=ignore_missing
            )
            assert list(varying.columns) == ["column"]
            assert not constants

    def test_leaves_input_unchanged(self, df):
        columns = list(df.columns)
        message_helpers.split_constant_columns(df, ignore_missing=True)
        assert list(df.columns) == columns

    @pytest.mark.parametrize("fraction", [0.0, 0.5, 1.5])
    def test_bad_fraction(self, df, fraction):
        with pytest.raises(ValueError, match=r"above 0\.5 and at most 1"):
            message_helpers.split_constant_columns(df, min_constant_fraction=fraction)


def _reaction(**inputs: list[tuple[str, str]]) -> reaction_pb2.Reaction:
    """Builds a Reaction with each input's components given as (SMILES, role) pairs."""
    reaction = reaction_pb2.Reaction()
    for key, components in inputs.items():
        for smiles, role in components:
            reaction.inputs[key].components.append(
                reaction_pb2.Compound(
                    identifiers=[
                        reaction_pb2.CompoundIdentifier(type="SMILES", value=smiles)
                    ],
                    reaction_role=role,
                )
            )
    return reaction


class TestSuggestColumnNames:
    @pytest.fixture
    def reactions(self) -> list[reaction_pb2.Reaction]:
        # Keys stand in for the input keys of a dataset; underscores keep them
        # usable as keyword arguments.
        return [
            _reaction(
                aryl_halide=[("ClC1=CC=CC=C1", "REACTANT"), ("O", "SOLVENT")],
                boronate=[("OB(O)C1=CC=CC=C1", "REACTANT")],
                ligand=[("P(C)(C)C", "CATALYST")],
                base=[("[OH-].[Na+]", "REAGENT"), ("O", "SOLVENT")],
                solvent=[("CC#N", "SOLVENT")],
                additive=[("C", "UNSPECIFIED")],
            ),
            _reaction(
                aryl_halide=[("BrC1=CC=CC=C1", "REACTANT"), ("O", "SOLVENT")],
                boronate=[("OB(O)C1=CC=CC=C1C", "REACTANT")],
                # A control reaction with a solvent in the ligand's place.
                ligand=[("CC#N", "SOLVENT")],
                base=[("[OH-].[K+]", "REAGENT"), ("CO", "SOLVENT")],
                solvent=[("CN(C)C=O", "SOLVENT")],
                additive=[("CC", "UNSPECIFIED")],
            ),
            # A reaction with no solvent input still leaves its role constant.
            _reaction(
                aryl_halide=[("IC1=CC=CC=C1", "REACTANT"), ("O", "SOLVENT")],
                boronate=[("OB(O)C1=CC=CC=C1", "REACTANT")],
                ligand=[("P(C)(C)C", "CATALYST")],
                base=[("[OH-].[Na+]", "REAGENT"), ("O", "SOLVENT")],
                additive=[("C", "UNSPECIFIED")],
            ),
        ]

    def test_suggest_column_names(self, reactions):
        df = message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, ignore_missing=True
        )
        names = message_helpers.suggest_column_names(df, reactions)
        assert names == {
            'inputs["aryl_halide"].components[0].identifiers[0].value': (
                "reactant_1.identifiers[0].value"
            ),
            'inputs["boronate"].components[0].identifiers[0].value': (
                "reactant_2.identifiers[0].value"
            ),
            'inputs["solvent"].components[0].identifiers[0].value': (
                "solvent.identifiers[0].value"
            ),
        }
        # Returned in column order.
        assert list(names) == [column for column in df.columns if column in names]
        # The ligand's role differs between reactions, the base has two components
        # among the columns, and the additive has no role.
        renamed = df.rename(columns=names)
        assert sorted(renamed.columns) == [
            'inputs["additive"].components[0].identifiers[0].value',
            'inputs["base"].components[0].identifiers[0].value',
            'inputs["base"].components[1].identifiers[0].value',
            'inputs["ligand"].components[0].identifiers[0].value',
            'inputs["ligand"].components[0].reaction_role',
            "reactant_1.identifiers[0].value",
            "reactant_2.identifiers[0].value",
            "solvent.identifiers[0].value",
        ]
        # Looking up the solvent leaves the reaction without one unchanged.
        assert "solvent" not in reactions[2].inputs

    def test_no_candidates(self):
        def reactions():
            raise AssertionError("reactions were read")
            yield

        df = pd.DataFrame({"reaction_id": ["a"]})
        assert not message_helpers.suggest_column_names(df, reactions())

    def test_numbering_follows_input_keys(self, reactions):
        df = message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, ignore_missing=True
        )
        names = message_helpers.suggest_column_names(df, reactions)
        reversed_names = message_helpers.suggest_column_names(
            df[list(reversed(df.columns))], iter(reactions)
        )
        assert reversed_names == names
        assert list(reversed_names) == list(reversed(names))

    def test_only_one_of_a_role(self, reactions):
        df = message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, ignore_missing=True
        )
        column = 'inputs["aryl_halide"].components[0].identifiers[0].value'
        names = message_helpers.suggest_column_names(df[[column]], reactions)
        assert names == {column: "reactant.identifiers[0].value"}

    def test_all_columns(self, reactions):
        # Every column, constant or not, is kept here, so the aryl halide shows two
        # components and keeps its names.
        df = message_helpers.messages_to_dataframe(reactions)
        names = message_helpers.suggest_column_names(df, reactions)
        assert set(names.values()) == {
            "reactant.identifiers[0].type",
            "reactant.identifiers[0].value",
            "reactant.reaction_role",
            "solvent.identifiers[0].type",
            "solvent.identifiers[0].value",
            "solvent.reaction_role",
        }
        assert {column.split(".")[0] for column in names} == {
            'inputs["boronate"]',
            'inputs["solvent"]',
        }

    def test_clash(self, reactions):
        df = message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, ignore_missing=True
        )
        df["solvent.identifiers[0].value"] = "taken"
        names = message_helpers.suggest_column_names(df, reactions)
        assert 'inputs["solvent"].components[0].identifiers[0].value' not in names
        assert "reactant_1.identifiers[0].value" in names.values()

    def test_other_columns(self):
        df = pd.DataFrame(
            {"reaction_id": ["a"], 0: [1], "outcomes[0].conversion.value": [1.0]}
        )
        assert not message_helpers.suggest_column_names(df, [])

    def test_no_reactions_with_component(self, reactions):
        df = message_helpers.messages_to_dataframe(
            reactions, drop_constant_columns=True, ignore_missing=True
        )
        assert not message_helpers.suggest_column_names(df, [reaction_pb2.Reaction()])


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("c1ccccc1 |f:0.1|", ("c1ccccc1", "|f:0.1|")),
        ("c1ccccc1", ("c1ccccc1", None)),
        # Trailing non-breaking spaces occur in real records; splitting there would
        # truncate a valid SMILES and report a block that is not present.
        ("c1ccccc1\xa0\xa0", ("c1ccccc1\xa0\xa0", None)),
        ("c1ccccc1 benzene", ("c1ccccc1 benzene", None)),
        ("", ("", None)),
    ],
)
def test_split_cxsmiles_extension(value, expected):
    assert message_helpers.split_cxsmiles_extension(value) == expected


@pytest.mark.parametrize(
    ("smiles", "expected"),
    [
        ("C[C@H](N)O |&1:1|", "CXSMILES"),
        ("C[C@H](N)O", "SMILES"),
        # Whitespace without a block is not an extension.
        ("c1ccccc1\xa0", "SMILES"),
    ],
)
def test_smiles_identifier_type(smiles, expected):
    assert message_helpers.smiles_identifier_type(smiles) == expected


def test_cxsmiles_is_a_structural_identifier():
    compound = reaction_pb2.Compound()
    compound.identifiers.add(type="CXSMILES", value="c1ccccc1 |f:0.1|")
    assert message_helpers.smiles_from_compound(compound) == "c1ccccc1"


@pytest.mark.parametrize(
    ("smiles", "expected"),
    [
        # Nothing to preserve: byte-identical to MolToSmiles.
        ("c1ccccc1", "c1ccccc1"),
        ("C[C@H](N)O", "C[C@H](N)O"),
        # Enhanced stereochemistry cannot be written as plain SMILES, so it stays.
        ("C[C@H](N)O |a:1|", "C[C@H](N)O |a:1|"),
        ("C[C@H](N)O |o1:1|", "C[C@H](N)O |o1:1|"),
        # Coordinate bonds live in the |C:| block, not inline; dropping it would leave
        # a plain single bond behind.
        ("Cl[Pd](Cl)<-P(C)(C)C", "C[P](C)(C)[Pd]([Cl])[Cl] |C:1.3|"),
        # Presentation and provenance fields are dropped.
        ("c1ccccc1 |$_R1;;;;;$|", "c1ccccc1"),
        ("CC |(0,0,;1,0,)|", "CC"),
    ],
)
def test_canonical_smiles_keeps_only_structural_fields(smiles, expected):
    assert message_helpers.canonical_smiles(Chem.MolFromSmiles(smiles)) == expected


@pytest.mark.parametrize(
    "smiles",
    [
        "Cl[Pd](Cl)<-P(C)(C)C",
        "C[C@H](N)O |o1:1|",
        "c1ccccc1",
        "CC(=O)Oc1ccccc1C(=O)O",
    ],
)
def test_canonical_smiles_round_trips_the_same_molecule(smiles):
    # Canonicalizing must not change the bonding. A dative bond written without its
    # |C:| block reads back as a single bond, and canonicalizing again cannot tell:
    # the result is idempotent, so the loss would be silent and permanent.
    mol = Chem.MolFromSmiles(smiles)
    back = Chem.MolFromSmiles(message_helpers.canonical_smiles(mol))
    assert back is not None
    assert sorted(bond.GetBondType() for bond in back.GetBonds()) == sorted(
        bond.GetBondType() for bond in mol.GetBonds()
    )


def test_enhanced_stereochemistry_survives_smiles_from_compound():
    compound = reaction_pb2.Compound()
    compound.identifiers.add(type="CXSMILES", value="C[C@H](N)O |o1:1|")
    smiles = message_helpers.smiles_from_compound(compound)
    assert smiles == "C[C@H](N)O |o1:1|"
    assert Chem.MolFromSmiles(smiles) is not None


def test_check_compound_identifiers_compares_enhanced_stereochemistry():
    """Identifiers that disagree about stereo are not the same assertion."""
    compound = reaction_pb2.Compound()
    compound.identifiers.add(type="SMILES", value="C[C@H](N)O")
    compound.identifiers.add(type="CXSMILES", value="C[C@H](N)O |o1:1|")
    with pytest.raises(ValueError, match="inconsistent"):
        message_helpers.check_compound_identifiers(compound)


def test_check_compound_identifiers_accepts_matching_stereo_groups():
    compound = reaction_pb2.Compound()
    compound.identifiers.add(type="CXSMILES", value="C[C@H](N)O |o1:1|")
    compound.identifiers.add(type="SMILES", value="C[C@H](N)O |o1:1|")
    message_helpers.check_compound_identifiers(compound)


_METHANE_MOLBLOCK = """
     RDKit          2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
"""


@pytest.mark.parametrize(
    ("identifier_type", "value"),
    [
        ("SMILES", "c1ccccc1"),
        ("CXSMILES", "C[C@H](N)O |o1:1|"),
        ("INCHI", "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"),
        ("MOLBLOCK", _METHANE_MOLBLOCK),
    ],
)
def test_canonical_smiles_for_identifier_matches_parsing_directly(
    identifier_type, value
):
    """The memoized result is what parsing and canonicalizing by hand produces."""
    number = reaction_pb2.CompoundIdentifier.CompoundIdentifierType.Value(
        identifier_type
    )
    loader = message_helpers._COMPOUND_IDENTIFIER_LOADERS[number]
    expected = message_helpers.canonical_smiles(loader(value))
    assert message_helpers.canonical_smiles_for_identifier(number, value) == expected


def test_canonical_smiles_for_identifier_keys_on_type_not_just_value():
    """The same string means different things as different identifier types.

    An InChI is not a SMILES, so caching on the value alone would let whichever
    type was seen first answer for both.
    """
    inchi = reaction_pb2.CompoundIdentifier.INCHI
    smiles = reaction_pb2.CompoundIdentifier.SMILES
    value = "InChI=1S/CH4/h1H4"
    assert message_helpers.canonical_smiles_for_identifier(inchi, value) == "C"
    assert message_helpers.canonical_smiles_for_identifier(smiles, value) is None


def test_canonical_smiles_for_identifier_returns_none_when_unparseable():
    smiles = reaction_pb2.CompoundIdentifier.SMILES
    unparseable = message_helpers.canonical_smiles_for_identifier(
        smiles, "not a molecule"
    )
    assert unparseable is None
    # A type no Mol can be built from is not a parse failure to report either.
    name = reaction_pb2.CompoundIdentifier.NAME
    assert message_helpers.canonical_smiles_for_identifier(name, "benzene") is None


def test_inconsistent_identifiers_are_reported_in_a_stable_order():
    """The offending SMILES render sorted, not in set-iteration order.

    A set renders in hash order, which varies from run to run, so the same
    dataset produced messages that could not be diffed against a previous run.
    """

    def message_for(values):
        compound = reaction_pb2.Compound()
        for value in values:
            compound.identifiers.add(value=value, type="SMILES")
        with pytest.raises(ValueError, match="inconsistent") as excinfo:
            message_helpers.check_compound_identifiers(compound)
        return str(excinfo.value)

    expected = "structural identifiers are inconsistent: ['Oc1ccccc1', 'c1ccccc1']"
    assert message_for(["c1ccccc1", "c1ccc(O)cc1"]) == expected
    # Insertion order must not show through either.
    assert message_for(["c1ccc(O)cc1", "c1ccccc1"]) == expected


def test_identifier_parses_unsanitized_separates_the_two_failure_modes():
    """Pentavalent nitrogen parses only once sanitization is skipped."""
    smiles = reaction_pb2.CompoundIdentifier.SMILES
    unsanitizable = "CN(C)(C)C"
    assert (
        message_helpers.canonical_smiles_for_identifier(smiles, unsanitizable) is None
    )
    assert message_helpers.identifier_parses_unsanitized(smiles, unsanitizable)
    assert not message_helpers.identifier_parses_unsanitized(smiles, "not a molecule")


def _compound(**identifiers) -> reaction_pb2.Compound:
    compound = reaction_pb2.Compound()
    for identifier_type, value in identifiers.items():
        compound.identifiers.add(type=identifier_type.upper(), value=value)
    return compound


def test_smiles_from_compound_prefers_cxsmiles():
    # CXSMILES is a superset, so the richer identifier wins whatever order they appear.
    compound = _compound(smiles="C[C@H](N)O", cxsmiles="C[C@H](N)O |o1:1|")
    assert message_helpers.smiles_from_compound(compound) == "C[C@H](N)O |o1:1|"


def test_smiles_from_compound_falls_back_to_other_structural_types():
    compound = _compound(inchi="InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H")
    assert message_helpers.smiles_from_compound(compound) == "c1ccccc1"


def test_smiles_from_compound_looks_past_a_malformed_identifier():
    # smiles_from_compound stops at the first structural identifier, so without the
    # fallback a good value recorded behind a bad one is never reached.
    compound = _compound(
        smiles="not a smiles", inchi="InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"
    )
    assert message_helpers.smiles_from_compound(compound) == "c1ccccc1"


def test_smiles_from_compound_is_none_without_a_readable_structure():
    assert message_helpers.smiles_from_compound(_compound(name="benzene")) is None


def test_structural_identifiers_skips_non_structural_and_empty_values():
    compound = _compound(
        name="benzene", smiles="", inchi="InChI=1S/C6H6/c1-2-4-6-5-3-1"
    )
    assert [
        identifier.type
        for identifier in message_helpers.structural_identifiers(compound)
    ] == [reaction_pb2.CompoundIdentifier.INCHI]


def test_mol_from_compound_prefers_cxsmiles():
    # The plain SMILES asserts one configuration where the CXSMILES records a group, so
    # picking by message order would build a Mol the source did not describe.
    compound = _compound(smiles="C[C@H](N)O", cxsmiles="C[C@H](N)O |o1:1|")
    mol, identifier = message_helpers.mol_from_compound(
        compound, return_identifier=True
    )
    assert identifier.type == reaction_pb2.CompoundIdentifier.CXSMILES
    assert mol.GetStereoGroups()


def test_mol_from_compound_looks_past_a_malformed_identifier():
    # A malformed identifier recorded ahead of a good one used to raise, which made
    # mol_from_compound fail on compounds smiles_from_compound could read.
    compound = _compound(inchi="not an inchi", smiles="c1ccccc1")
    assert Chem.MolToSmiles(message_helpers.mol_from_compound(compound)) == "c1ccccc1"
    # molblock_from_compound reaches the same Mol, so it generates rather than failing.
    assert "M  END" in message_helpers.molblock_from_compound(compound)


def test_get_product_yield_is_none_for_a_yield_that_is_not_a_percentage():
    # float_value states no scale, so reading it as a percentage would invent one; an
    # unset percentage reads as 0.0 through protobuf, which is a real yield value.
    product = reaction_pb2.ProductCompound()
    measurement = product.measurements.add(type="YIELD")
    measurement.float_value.value = 0.62
    assert message_helpers.get_product_yield(product) is None
    assert (
        message_helpers.get_product_yield(product, as_measurement=True) is measurement
    )

    unset = reaction_pb2.ProductCompound()
    unset.measurements.add(type="YIELD", percentage={})
    assert message_helpers.get_product_yield(unset) is None


def test_reaction_smiles_without_agents_drops_the_middle_block():
    value = message_helpers.reaction_smiles_without_agents("CC.CCO>CO.[Pd]>CCC")
    assert value is not None
    assert value.count(">") == 2
    assert "[Pd]" not in value


def test_reaction_smiles_without_agents_keeps_atom_mapping():
    value = message_helpers.reaction_smiles_without_agents(
        "[CH3:1][OH:2].[C:3](=O)O>CCO.[Na+]>[CH3:1][O:2][C:3]=O"
    )
    assert value is not None
    for atom_map in (":1]", ":2]", ":3]"):
        assert atom_map in value
    assert "[Na+]" not in value


def _stereo_groups(reaction_smiles: str):
    """Returns (degree, chiral tag) for every atom RDKit reads in a stereo group."""
    reaction = rdChemReactions.ReactionFromSmarts(reaction_smiles, useSmiles=True)
    return [
        (atom.GetDegree(), atom.GetChiralTag().name)
        for mols in (reaction.GetReactants(), reaction.GetProducts())
        for mol in mols
        for group in mol.GetStereoGroups()
        for atom in group.GetAtoms()
    ]


@pytest.mark.parametrize(
    "value",
    [
        "C[C@H](N)O.CCO>CO>C[C@H](N)OCC |o1:1|",
        "CCO.C[C@H](N)O>CO>C[C@H](N)OCC |o1:4|",
        "(C[C@H](N)O.Cl).BrC>CO>C[C@H](N)OCC |o1:1|",
        "BrC.(C[C@H](N)O.Cl)>CO>C[C@H](N)OCC |o1:3|",
        # A Kekule ring sorts first as written and after CC... once sanitized.
        "C1=CC=CC=C1.CC[C@H](F)Cl>O>C |o1:8|",
        "C>O>C1=CC=CC=C1.CC[C@H](F)Cl |o1:10|",
    ],
)
def test_reaction_smiles_without_agents_reindexes_enhanced_stereochemistry(value):
    # Asserting the block is present is not enough: RDKit numbers the extension against
    # the order templates were added and then writes them sorted, so removing agents in
    # place left |o1:1| marking whichever atom landed at that index -- an achiral CH2 in
    # the first case, or an achiral O on a multi-fragment salt wrapped in (...) before
    # RDKit sorts. Compare the atoms RDKit actually reads back.
    without_agents = message_helpers.reaction_smiles_without_agents(value)
    assert without_agents is not None
    assert "|o1:" in without_agents
    assert _stereo_groups(without_agents) == _stereo_groups(value)
    assert _stereo_groups(value) == [(3, "CHI_TETRAHEDRAL_CCW")]


def test_reaction_smiles_without_agents_keeps_a_coordinate_bond_on_its_atoms():
    # |C:...| numbers atoms and bonds in the same order stereo groups number atoms.
    # Numbered against the unsanitized order, it names a bond past the end of the
    # template, and RDKit cannot read the string back.
    without_agents = message_helpers.reaction_smiles_without_agents(
        "C1=CC=CC=C1.C[31P](C)(C)->[Pd](Cl)Cl>O>C"
    )
    assert without_agents is not None
    reaction = rdChemReactions.ReactionFromSmarts(without_agents, useSmiles=True)
    dative = [
        (bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol())
        for mol in reaction.GetReactants()
        for bond in mol.GetBonds()
        if bond.GetBondType() == Chem.BondType.DATIVE
    ]
    assert dative == [("P", "Pd")]


@pytest.mark.parametrize("value", [">>", "CCO>>", ">CO.[Pd]>", ">>CCC"])
def test_reaction_smiles_without_agents_rejects_a_half_reaction(value):
    # A recorded value listing only agents collapses to ">>", and a half reaction is not
    # a restatement of anything; both must fall through to generation rather than be
    # published as a truthy string.
    assert message_helpers.reaction_smiles_without_agents(value) is None


def test_reaction_smiles_without_agents_survives_a_malformed_extension():
    # RDKit raises RuntimeError here, not ValueError; catching only ValueError let this
    # escape and kill a corpus-wide run naming neither the reaction nor the string.
    assert message_helpers.reaction_smiles_without_agents("C>>C |bogus|") is None


@pytest.mark.parametrize("value", ["not a reaction", "CCO", "C[Xx]C>CO>CCC"])
def test_reaction_smiles_without_agents_is_none_when_unreadable(value):
    assert message_helpers.reaction_smiles_without_agents(value) is None


def _reaction_with_components() -> reaction_pb2.Reaction:
    reaction = reaction_pb2.Reaction(reaction_id="ord-0001")
    reaction.inputs["a"].components.append(_compound(smiles="c1ccccc1"))
    reaction.outcomes.add().products.add().identifiers.add(
        type="SMILES", value="Cc1ccccc1"
    )
    return reaction


def test_generate_reaction_smiles_can_exclude_agents():
    reaction = _reaction_with_components()
    catalyst = reaction.inputs["cat"].components.add(reaction_role="CATALYST")
    catalyst.identifiers.add(type="SMILES", value="[Pd]")
    assert "[Pd]" in message_helpers.generate_reaction_smiles(reaction)
    assert "[Pd]" not in message_helpers.generate_reaction_smiles(
        reaction, include_agents=False
    )


def test_generate_reaction_smiles_ignores_an_unreadable_agent_it_will_not_emit():
    # A component the result would not carry is never parsed, so it cannot fail the
    # reaction; this is what keeps a NAME-only ligand from nulling the column.
    reaction = _reaction_with_components()
    ligand = reaction.inputs["cat"].components.add(reaction_role="CATALYST")
    ligand.identifiers.add(type="NAME", value="ItBu")
    assert message_helpers.generate_reaction_smiles(
        reaction, allow_incomplete=False, include_agents=False
    )
    with pytest.raises(ValueError, match="no readable structure"):
        message_helpers.generate_reaction_smiles(
            reaction, allow_incomplete=False, include_agents=True
        )


def test_generate_reaction_smiles_keeps_enhanced_stereochemistry():
    # Component CXSMILES blocks cannot be joined into a reaction string; the reaction is
    # assembled from parsed components so RDKit emits one block with correct indices.
    reaction = reaction_pb2.Reaction(reaction_id="ord-0001")
    reaction.inputs["a"].components.append(_compound(cxsmiles="C[C@H](N)O |o1:1|"))
    reaction.inputs["b"].components.append(_compound(smiles="CBr"))
    reaction.outcomes.add().products.add().identifiers.add(
        type="SMILES", value="C[C@H](N)OC"
    )
    generated = message_helpers.generate_reaction_smiles(reaction)
    assert "|o1:" in generated
    assert _stereo_groups(generated) == [(3, "CHI_TETRAHEDRAL_CCW")]


def test_generate_reaction_smiles_reindexes_multifragment_and_dative_components():
    # Multi-fragment salts sort with RDKit's outer (...) and dative complexes sort with
    # inline -> rather than their component CXSMILES strings.
    salt_reaction = reaction_pb2.Reaction(reaction_id="ord-0001")
    salt_reaction.inputs["a"].components.append(
        _compound(cxsmiles="C[C@H](N)O.Cl |o1:1|")
    )
    salt_reaction.inputs["b"].components.append(_compound(smiles="CBr"))
    salt_reaction.outcomes.add().products.add().identifiers.add(
        type="SMILES", value="CN[C@@H](C)O"
    )
    salt_smiles = message_helpers.generate_reaction_smiles(salt_reaction)
    assert _stereo_groups(salt_smiles) == [(3, "CHI_TETRAHEDRAL_CCW")]
    derived = message_helpers.derived_reaction_smiles(salt_reaction)
    assert derived is not None
    assert _stereo_groups(derived) == [(3, "CHI_TETRAHEDRAL_CCW")]

    dative_reaction = reaction_pb2.Reaction(reaction_id="ord-0002")
    dative_reaction.inputs["a"].components.append(
        _compound(smiles="C[31P](C)(C)->[Pd](Cl)Cl")
    )
    dative_reaction.inputs["b"].components.append(_compound(smiles="C[31P](C)(C)=O"))
    dative_reaction.outcomes.add().products.add().identifiers.add(
        type="SMILES", value="CC"
    )
    dative_smiles = message_helpers.generate_reaction_smiles(dative_reaction)
    parsed = rdChemReactions.ReactionFromSmarts(dative_smiles, useSmiles=True)
    assert [Chem.MolToCXSmiles(mol) for mol in parsed.GetReactants()] == [
        "C[31P](C)(C)[Pd]([Cl])[Cl] |C:1.3|",
        "C[31P](C)(C)=O",
    ]


def test_generate_reaction_smiles_splits_multifragment_agents():
    # RDKit's reaction parser rejects (...) in >agents>, so multi-fragment salts
    # and complexes in agents must be emitted as dot-separated fragments that RDKit can
    # parse back, keeping stoichiometry and fragment enhanced stereochemistry.
    reaction = _reaction_with_components()
    base = reaction.inputs["base"].components.add(reaction_role="REAGENT")
    base.identifiers.add(type="SMILES", value="[Na+].[OH-]")
    catalyst = reaction.inputs["cat"].components.add(reaction_role="CATALYST")
    catalyst.identifiers.add(type="SMILES", value="CC(=O)[O-].CC(=O)[O-].[Pd+2]")
    ligand = reaction.inputs["lig"].components.add(reaction_role="CATALYST")
    ligand.identifiers.add(type="CXSMILES", value="C[C@H](N)O.Cl |o1:1|")
    generated = message_helpers.generate_reaction_smiles(reaction)
    assert (
        message_helpers.get_reaction_smiles(reaction, generate_if_missing=True)
        == generated
    )
    message_helpers.validate_reaction_smiles(generated)
    parsed = rdChemReactions.ReactionFromSmarts(generated, useSmiles=True)
    assert [Chem.MolToCXSmiles(mol) for mol in parsed.GetAgents()] == [
        "CC(=O)[O-]",
        "CC(=O)[O-]",
        "C[C@H](N)O |o1:1|",
        "Cl",
        "[Na+]",
        "[OH-]",
        "[Pd+2]",
    ]


def test_derived_reaction_smiles_normalizes_a_recorded_identifier():
    reaction = reaction_pb2.Reaction(reaction_id="ord-0001")
    reaction.identifiers.add(
        type="REACTION_SMILES", value="[CH3:1][OH:2].[C:3](=O)O>CCO>[CH3:1][O:2][C:3]=O"
    )
    value = message_helpers.derived_reaction_smiles(reaction)
    assert value is not None
    assert ":1]" in value  # Mapping survives, which is why the recorded value is kept.
    assert value.count(">") == 2  # Agents do not.


def test_derived_reaction_smiles_generates_when_nothing_is_recorded():
    assert (
        message_helpers.derived_reaction_smiles(_reaction_with_components())
        == "c1ccccc1>>Cc1ccccc1"
    )


@pytest.mark.parametrize("recorded", ["not a reaction", ">>", "CCO>>", "C>>C |bogus|"])
def test_derived_reaction_smiles_generates_when_the_recorded_value_is_unusable(
    recorded,
):
    reaction = _reaction_with_components()
    reaction.identifiers.add(type="REACTION_SMILES", value=recorded)
    assert message_helpers.derived_reaction_smiles(reaction) == "c1ccccc1>>Cc1ccccc1"


def test_derived_reaction_smiles_prefers_cxsmiles_among_recorded_identifiers():
    # The reaction-level twin of the compound-level preference, recorded SMILES first so
    # this pins the order rather than the iteration.
    reaction = reaction_pb2.Reaction(reaction_id="ord-0001")
    reaction.identifiers.add(type="REACTION_SMILES", value="C[C@H](N)O>>C[C@H](N)OC")
    reaction.identifiers.add(
        type="REACTION_CXSMILES", value="C[C@H](N)O>>C[C@H](N)OC |o1:1|"
    )
    preferred = message_helpers.derived_reaction_smiles(reaction)
    assert preferred is not None
    assert "|o1:" in preferred


def test_generate_reaction_smiles_rejects_an_unparseable_component(monkeypatch):
    # RDKit accepts a null template and then dies with SIGSEGV when writing it, which no
    # caller can catch, so this has to surface as the ValueError callers already handle.
    # Only a MolToSmiles/MolFromSmiles round-trip failure reaches it -- rare enough that
    # it needs simulating, bad enough that the guard has to be there. Patching Chem here
    # reaches only the assembly: smiles_from_compound goes through the loader table,
    # which holds the original function.
    monkeypatch.setattr(message_helpers.Chem, "MolFromSmiles", lambda *_, **__: None)
    with pytest.raises(ValueError, match="cannot parse component SMILES"):
        message_helpers.generate_reaction_smiles(_reaction_with_components())


def test_derived_reaction_smiles_is_none_when_a_reactant_cannot_be_read():
    reaction = _reaction_with_components()
    reaction.inputs["b"].components.append(_compound(name="mystery reactant"))
    assert message_helpers.derived_reaction_smiles(reaction) is None


def _identifiers(reaction: reaction_pb2.Reaction) -> list[tuple[str, str, str]]:
    """Returns ``(role, identifier type name, value)`` for every component."""
    name = reaction_pb2.CompoundIdentifier.CompoundIdentifierType.Name
    role_name = reaction_pb2.ReactionRole.ReactionRoleType.Name
    rows = [
        (role_name(component.reaction_role), name(identifier.type), identifier.value)
        for key in sorted(reaction.inputs)
        for component in reaction.inputs[key].components
        for identifier in component.identifiers
    ]
    rows.extend(
        ("PRODUCT", name(identifier.type), identifier.value)
        for outcome in reaction.outcomes
        for product in outcome.products
        for identifier in product.identifiers
    )
    return rows


def test_reaction_from_smiles_keeps_enhanced_stereochemistry():
    # A component's stereo group is chemistry the reaction SMILES recorded; writing the
    # component with plain MolToSmiles would assert one configuration instead.
    reaction = message_helpers.reaction_from_smiles(
        "C[C@H](N)O.CC(=O)Cl>>C[C@H](NC(C)=O)O |o1:1|"
    )
    assert ("REACTANT", "CXSMILES", "C[C@H](N)O |o1:1|") in _identifiers(reaction)
    # The type follows the value, so validation does not warn about a mistyped block.
    assert (
        reaction.identifiers[0].type
        == reaction_pb2.ReactionIdentifier.REACTION_CXSMILES
    )


def test_reaction_from_smiles_keeps_coordinate_bonds():
    reaction = message_helpers.reaction_from_smiles("Cl[Pd](Cl)<-P(C)(C)C.CC=O>>CCO")
    assert (
        "REACTANT",
        "CXSMILES",
        "C[P](C)(C)[Pd]([Cl])[Cl] |C:1.3|",
    ) in _identifiers(reaction)


def test_reaction_from_smiles_strips_atom_maps_from_agents_too():
    # Every component comes off the parsed reaction, so agents lose their atom maps
    # along with the reactants and products rather than keeping them.
    reaction = message_helpers.reaction_from_smiles(
        "[CH3:1][C:2](=O)O>[CH3:3][OH:4]>[CH3:1][C:2](=O)OC"
    )
    assert ("REAGENT", "SMILES", "CO") in _identifiers(reaction)
    assert all(":" not in value for _, _, value in _identifiers(reaction))


def test_molblock_from_compound_regenerates_an_unreadable_recorded_value():
    # A MOLBLOCK that will not parse is not a MolBlock; the readable SMILES recorded
    # alongside it describes the compound and can produce one.
    compound = _compound(molblock="not a molblock", smiles="c1ccccc1")
    molblock = message_helpers.molblock_from_compound(compound)
    assert "M  END" in molblock
    assert Chem.MolToSmiles(Chem.MolFromMolBlock(molblock)) == "c1ccccc1"


def test_molblock_from_compound_keeps_a_readable_recorded_value():
    # Returned as deposited, so the atom coordinates a MolBlock exists to carry survive.
    compound = _compound(molblock=_BENZENE_MOLBLOCK, smiles="c1ccccc1")
    assert message_helpers.molblock_from_compound(compound) == _BENZENE_MOLBLOCK


def test_molblock_from_compound_raises_without_a_readable_structure():
    with pytest.raises(ValueError, match="no valid structural identifier"):
        message_helpers.molblock_from_compound(_compound(name="benzene"))


# A carbon with five single bonds: RDKit reads the connection table but refuses to
# sanitize the valence. ORD carries structures like this (organometallics, charged-N
# rings), and validation warns about them rather than rejecting them.
_UNSANITIZABLE_MOLBLOCK = """penta
  test

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    1.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
  1  6  1  0  0  0  0
M  END"""


def test_molblock_from_compound_keeps_an_unsanitizable_recorded_value():
    # The check asks whether the value is a MolBlock, not whether it describes a
    # sanitizable molecule; regenerating here would discard deposited coordinates.
    assert Chem.MolFromMolBlock(_UNSANITIZABLE_MOLBLOCK) is None
    compound = _compound(molblock=_UNSANITIZABLE_MOLBLOCK)
    assert message_helpers.molblock_from_compound(compound) == _UNSANITIZABLE_MOLBLOCK

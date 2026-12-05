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

"""Tests for ord_schema.convert.scripts.convert_reaction_smiles."""

import logging
import pathlib
import re

import pytest
from rdkit import Chem

from ord_schema import datasets, message_helpers
from ord_schema.convert.scripts import convert_reaction_smiles
from ord_schema.proto import dataset_pb2, reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"
REACTIONS_SMI = TESTDATA / "reactions.smi"

ROLES = reaction_pb2.ReactionRole
IDENTIFIER = reaction_pb2.ReactionIdentifier

PROVENANCE_ARGS = [
    "--name",
    "Imported",
    "--description",
    "Reactions from a test file",
    "--email",
    "test@example.com",
    "--person-name",
    "Test Depositor",
    "--created-date",
    "2026-12-04",
]


def _structures(
    reaction: reaction_pb2.Reaction,
) -> set[tuple[int, str]]:
    """Returns (role, canonical SMILES) for every input component and product."""
    structures = set()
    for reaction_input in reaction.inputs.values():
        for component in reaction_input.components:
            structures.add(
                (
                    component.reaction_role,
                    message_helpers.smiles_from_compound(component),
                )
            )
    for outcome in reaction.outcomes:
        for product in outcome.products:
            structures.add(
                (product.reaction_role, message_helpers.smiles_from_compound(product))
            )
    return structures


def _reaction_with_roles() -> reaction_pb2.Reaction:
    """Returns a Reaction with reactants, solvent, salt, catalyst, and product."""
    reaction = reaction_pb2.Reaction(reaction_id="ord-0123456789abcdef0123456789abcdef")
    reaction_input = reaction.inputs["mixture"]
    for smiles, role in (
        ("Brc1ccccc1", ROLES.REACTANT),
        ("OB(O)c1ccccc1", ROLES.REACTANT),
        ("C1CCOC1", ROLES.SOLVENT),
        ("O=C([O-])[O-].[K+].[K+]", ROLES.REAGENT),
        ("[Pd]", ROLES.CATALYST),
    ):
        component = reaction_input.components.add(reaction_role=role)
        component.identifiers.add(type="SMILES", value=smiles)
    product = reaction.outcomes.add().products.add(reaction_role=ROLES.PRODUCT)
    product.identifiers.add(type="SMILES", value="c1ccc(-c2ccccc2)cc1")
    return reaction


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------


def test_parse_reaction_smiles_groups_fragments():
    reaction = convert_reaction_smiles.parse_reaction_smiles(
        "[Na+].[OH-].CC(=O)O>[K+].[K+].[O-]C([O-])=O>CC(=O)[O-].[Na+].O"
        " |f:0.1,3.4.5,6.7|"
    )
    reactants = [Chem.MolToSmiles(mol) for mol in reaction.GetReactants()]
    agents = [Chem.MolToSmiles(mol) for mol in reaction.GetAgents()]
    products = [Chem.MolToSmiles(mol) for mol in reaction.GetProducts()]
    assert reactants == ["[Na+].[OH-]", "CC(=O)O"]
    assert agents == ["O=C([O-])[O-].[K+].[K+]"]
    assert products == ["CC(=O)[O-].[Na+]", "O"]


def test_parse_reaction_smiles_joins_nonadjacent_fragments():
    reaction = convert_reaction_smiles.parse_reaction_smiles(
        "[Na+].CC(=O)O.[OH-]>>CC(=O)O |f:0.2|"
    )
    assert [Chem.MolToSmiles(mol) for mol in reaction.GetReactants()] == [
        "[Na+].[OH-]",
        "CC(=O)O",
    ]


def test_parse_reaction_smiles_keeps_stereo_groups():
    reaction = convert_reaction_smiles.parse_reaction_smiles(
        "C[C@H](O)CC.[Na+].[Cl-]>>C[C@H](Cl)CC |o1:1,&1:8,f:1.2|"
    )
    reactants = [Chem.MolToCXSmiles(mol) for mol in reaction.GetReactants()]
    assert reactants == ["CC[C@H](C)O |o1:2|", "[Cl-].[Na+]"]
    assert Chem.MolToCXSmiles(reaction.GetProductTemplate(0)) == "CC[C@H](C)Cl |&1:2|"


def test_parse_reaction_smiles_ignores_f_inside_atom_labels():
    reaction = convert_reaction_smiles.parse_reaction_smiles("C*.O>>CO |$;f:0.1$|")
    assert reaction.GetNumReactantTemplates() == 2


@pytest.mark.parametrize(
    ("reaction_smiles", "match"),
    [
        ("not a reaction", r"cannot read reaction SMILES"),
        ("C(C>>C", r"cannot read reaction SMILES"),
        ("C>>C>>C", r"cannot read reaction SMILES"),
        (">>", r"has no molecules"),
        ("CC>>CO |f:0.5|", r"names fragment 5, but the reaction has 2 fragments"),
        ("CC>>CO |f:0.1|", r"joins fragments with different reaction roles"),
    ],
)
def test_parse_reaction_smiles_rejects(reaction_smiles, match):
    with pytest.raises(ValueError, match=match):
        convert_reaction_smiles.parse_reaction_smiles(reaction_smiles)


def test_write_reaction_smiles_reads_back():
    reaction = convert_reaction_smiles.parse_reaction_smiles(
        "[CH3:1][OH:2].C[C@H](O)CC>[Na+].[Cl-]>[CH3:1][Cl:3].C[C@H](Cl)CC"
        " |o1:3,&1:12,f:2.3|"
    )
    written = convert_reaction_smiles.write_reaction_smiles(reaction)
    # The grouped agent is written fragment by fragment; RDKit cannot read it whole.
    assert ">[Na+].[Cl-]>" in written
    back = convert_reaction_smiles.parse_reaction_smiles(written)
    for original, reread in (
        (reaction.GetReactants(), back.GetReactants()),
        (reaction.GetProducts(), back.GetProducts()),
    ):
        assert [Chem.MolToCXSmiles(mol) for mol in reread] == [
            Chem.MolToCXSmiles(mol) for mol in original
        ]
    assert [Chem.MolToSmiles(mol) for mol in back.GetAgents()] == ["[Na+]", "[Cl-]"]


def test_write_reaction_smiles_keeps_stereo_groups_on_their_atoms():
    # Canonical output would write ethanol first, ahead of the stereocenter the
    # extension indexes.
    reaction = convert_reaction_smiles.parse_reaction_smiles(
        "C[C@H](N)CC.OCC>>C[C@H](N)CC |&1:1|"
    )
    back = convert_reaction_smiles.parse_reaction_smiles(
        convert_reaction_smiles.write_reaction_smiles(reaction)
    )
    assert [Chem.MolToCXSmiles(mol) for mol in back.GetReactants()] == [
        "CC[C@H](C)N |&1:2|",
        "CCO",
    ]


# ---------------------------------------------------------------------------
# Import
# ---------------------------------------------------------------------------


def test_reaction_from_line_mapped():
    line = (
        "[CH3:1][C:2](=O)[OH:3].[OH:4][CH2:5][CH3:6]>[H+]>"
        "[CH3:1][C:2](=O)[O:4][CH2:5][CH3:6].[OH2:3]"
    )
    reaction = convert_reaction_smiles.reaction_from_line(line)
    (identifier,) = reaction.identifiers
    assert identifier.type == IDENTIFIER.REACTION_SMILES
    assert identifier.value == line
    assert identifier.is_mapped
    assert _structures(reaction) == {
        (ROLES.REACTANT, "CC(=O)O"),
        (ROLES.REACTANT, "CCO"),
        (ROLES.REAGENT, "[H+]"),
        (ROLES.PRODUCT, "CCOC(C)=O"),
        (ROLES.PRODUCT, "O"),
    }
    # Atom maps stay on the reaction identifier, not the components.
    components = reaction.inputs["from_reaction_smiles"].components
    assert all(":" not in component.identifiers[0].value for component in components)
    assert all(component.amount.HasField("unmeasured") for component in components)


def test_reaction_from_line_unmapped_leaves_is_mapped_unset():
    reaction = convert_reaction_smiles.reaction_from_line("CC>>CO")
    assert not reaction.identifiers[0].HasField("is_mapped")


@pytest.mark.parametrize(
    ("line", "reaction_smiles", "title"),
    [
        ("CC>>CO", "CC>>CO", ""),
        ("CC>>CO\tord-1", "CC>>CO", "ord-1"),
        ("CC>>CO  name with spaces", "CC>>CO", "name with spaces"),
        ("CC>>CO\ttitle  \n", "CC>>CO", "title"),
        ("CC>>CO\tUS123\t[0012]\t2001", "CC>>CO", "US123\t[0012]\t2001"),
        ("C[C@H](O)CC>>CC |o1:1|", "C[C@H](O)CC>>CC |o1:1|", ""),
        ("C[C@H](O)CC>>CC |o1:1|\tid-2", "C[C@H](O)CC>>CC |o1:1|", "id-2"),
    ],
)
def test_reaction_from_line_title(line, reaction_smiles, title):
    reaction = convert_reaction_smiles.reaction_from_line(line)
    assert reaction.identifiers[0].value == reaction_smiles
    titles = [
        identifier.value
        for identifier in reaction.identifiers
        if identifier.type == IDENTIFIER.CUSTOM
        and identifier.details == convert_reaction_smiles.TITLE_DETAILS
    ]
    assert titles == ([title] if title else [])


def test_reaction_from_line_unclosed_extension():
    with pytest.raises(ValueError, match=r"CXSMILES extension is not closed"):
        convert_reaction_smiles.reaction_from_line("CC>>CO |f:0.1")


def test_reaction_from_line_cxsmiles():
    reaction = convert_reaction_smiles.reaction_from_line(
        "CC(=O)Cl.C[C@H](N)c1ccccc1>[K+].[K+].[O-]C([O-])=O>"
        "CC(=O)N[C@@H](C)c1ccccc1.[K+].[Cl-] |&1:5,f:2.3.4,6.7|"
    )
    assert reaction.identifiers[0].type == IDENTIFIER.REACTION_CXSMILES
    components = reaction.inputs["from_reaction_smiles"].components
    by_role = {
        (component.reaction_role, component.identifiers[0].type)
        for component in components
    }
    assert (ROLES.REACTANT, reaction_pb2.CompoundIdentifier.CXSMILES) in by_role
    assert _structures(reaction) == {
        (ROLES.REACTANT, "CC(=O)Cl"),
        (ROLES.REACTANT, "C[C@H](N)c1ccccc1 |&1:1|"),
        (ROLES.REAGENT, "O=C([O-])[O-].[K+].[K+]"),
        (ROLES.PRODUCT, "CC(=O)N[C@@H](C)c1ccccc1"),
        (ROLES.PRODUCT, "[Cl-].[K+]"),
    }


def test_read_reaction_smiles():
    reactions = convert_reaction_smiles.read_reaction_smiles(REACTIONS_SMI)
    assert len(reactions) == 3
    assert reactions[0].identifiers[0].is_mapped
    assert reactions[0].identifiers[1].value == "Fischer esterification"
    assert reactions[1].identifiers[0].type == IDENTIFIER.REACTION_CXSMILES
    assert len(reactions[2].identifiers) == 1


def test_read_reaction_smiles_names_the_bad_line(tmp_path):
    path = tmp_path / "bad.smi"
    path.write_text("# header\nCC>>CO\n\nCC(>>CO\n")
    with pytest.raises(
        ValueError, match=r"bad\.smi, line 4: cannot read reaction SMILES"
    ):
        convert_reaction_smiles.read_reaction_smiles(path)


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------


def test_reaction_smiles_for_export_prefers_recorded_cxsmiles():
    reaction = _reaction_with_roles()
    reaction.identifiers.add(type="REACTION_SMILES", value="CC>>CO")
    reaction.identifiers.add(type="REACTION_CXSMILES", value="[CH3:1]C>>[CH3:1]O |f:0|")
    assert (
        convert_reaction_smiles.reaction_smiles_for_export(reaction)
        == "[CH3:1]C>>[CH3:1]O |f:0|"
    )


@pytest.mark.parametrize(
    ("recorded", "exported"),
    [
        ("CC>>CO trailing name", "CC>>CO"),
        (" C[C@H](O)CC>>CC |o1:1|\tname ", "C[C@H](O)CC>>CC |o1:1|"),
    ],
)
def test_reaction_smiles_for_export_trims_recorded(recorded, exported):
    reaction = reaction_pb2.Reaction()
    reaction.identifiers.add(type="REACTION_CXSMILES", value=recorded)
    assert convert_reaction_smiles.reaction_smiles_for_export(reaction) == exported


def test_reaction_smiles_for_export_passes_over_unreadable(caplog):
    reaction = _reaction_with_roles()
    reaction.identifiers.add(type="REACTION_CXSMILES", value="C(C>>C |f:0|")
    reaction.identifiers.add(type="REACTION_SMILES", value="CC>>CO")
    with caplog.at_level(logging.WARNING):
        assert convert_reaction_smiles.reaction_smiles_for_export(reaction) == "CC>>CO"
    assert "passing over an unreadable recorded reaction SMILES" in caplog.text


def test_reaction_smiles_for_export_generates():
    reaction = _reaction_with_roles()
    exported = convert_reaction_smiles.reaction_smiles_for_export(reaction)
    assert exported == message_helpers.generate_reaction_smiles(reaction)


def test_reaction_smiles_for_export_warns_about_missing_structures(caplog):
    reaction = _reaction_with_roles()
    ligand = reaction.inputs["mixture"].components.add(reaction_role=ROLES.REAGENT)
    ligand.identifiers.add(type="NAME", value="XPhos")
    workup_only = reaction.inputs["workup"].components.add(reaction_role=ROLES.WORKUP)
    workup_only.identifiers.add(type="NAME", value="brine")
    with caplog.at_level(logging.WARNING):
        convert_reaction_smiles.reaction_smiles_for_export(reaction)
    assert "1 component(s) without a readable structure left out" in caplog.text


def test_reaction_smiles_for_export_raises_without_structures():
    reaction = reaction_pb2.Reaction()
    reaction.inputs["a"].components.add(reaction_role=ROLES.REACTANT).identifiers.add(
        type="NAME", value="something"
    )
    with pytest.raises(ValueError, match=r"no valid reactants or products"):
        convert_reaction_smiles.reaction_smiles_for_export(reaction)


def test_round_trip_keeps_structures_and_roles(tmp_path):
    reaction = _reaction_with_roles()
    path = tmp_path / "out.smi"
    assert convert_reaction_smiles.write_reaction_smiles_file([reaction], path) == 1
    reaction_smiles, reaction_id = path.read_text().rstrip("\n").split("\t")
    assert reaction_id == reaction.reaction_id
    (back,) = convert_reaction_smiles.read_reaction_smiles(path)
    # Solvents and catalysts come back as reagents; the agent salt splits into ions.
    assert _structures(back) == {
        (ROLES.REACTANT, "Brc1ccccc1"),
        (ROLES.REACTANT, "OB(O)c1ccccc1"),
        (ROLES.REAGENT, "C1CCOC1"),
        (ROLES.REAGENT, "O=C([O-])[O-]"),
        (ROLES.REAGENT, "[K+]"),
        (ROLES.REAGENT, "[Pd]"),
        (ROLES.PRODUCT, "c1ccc(-c2ccccc2)cc1"),
    }
    assert back.identifiers[0].value == reaction_smiles


def test_round_trip_keeps_atom_maps(tmp_path):
    (reaction,) = convert_reaction_smiles.read_reaction_smiles(REACTIONS_SMI)[:1]
    path = tmp_path / "out.smi"
    convert_reaction_smiles.write_reaction_smiles_file([reaction], path)
    (back,) = convert_reaction_smiles.read_reaction_smiles(path)
    assert back.identifiers[0] == reaction.identifiers[0]
    assert _structures(back) == _structures(reaction)


def test_write_reaction_smiles_file_skips_unwritable(tmp_path, caplog):
    empty = reaction_pb2.Reaction(reaction_id="ord-empty")
    path = tmp_path / "out.smi"
    with caplog.at_level(logging.WARNING):
        count = convert_reaction_smiles.write_reaction_smiles_file(
            [empty, _reaction_with_roles()], path
        )
    assert count == 1
    assert "Skipping ord-empty" in caplog.text
    assert len(path.read_text().splitlines()) == 1


def test_write_reaction_smiles_file_keeps_the_previous_file_when_a_write_fails(
    tmp_path, fail_writes_partway
):
    path = tmp_path / "out.smi"
    path.write_text("previous", encoding="utf-8")
    fail_writes_partway()
    with pytest.raises(OSError, match=r"^disk full$"):
        convert_reaction_smiles.write_reaction_smiles_file(
            [_reaction_with_roles()], path
        )
    assert path.read_text(encoding="utf-8") == "previous"
    assert list(tmp_path.iterdir()) == [path]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        ("dataset.pb", True),
        ("dataset.pb.gz", True),
        ("dataset.pbtxt", True),
        ("dataset.txtpb", True),
        ("dataset.binpb", True),
        ("dataset.json", True),
        ("dataset.json.gz", True),
        ("dataset.parquet", True),
        ("dataset.parquet.gz", False),
        ("reactions.smi", False),
        ("reactions.txt", False),
        ("reactions.rdf", False),
        ("reactions", False),
        ("reactions.gz", False),
    ],
)
def test_is_dataset_path(path, expected):
    assert convert_reaction_smiles.is_dataset_path(path) is expected


def test_main_import_validates(tmp_path):
    output = tmp_path / "dataset.pbtxt"
    args = convert_reaction_smiles.parse_args(
        ["--input", str(REACTIONS_SMI), "--output", str(output), *PROVENANCE_ARGS]
    )
    convert_reaction_smiles.main(args)
    dataset = datasets.load_dataset(output, as_dataset=True)
    assert dataset.name == "Imported"
    assert len(dataset.reactions) == 3
    record_created = dataset.reactions[0].provenance.record_created
    assert record_created.person.email == "test@example.com"
    assert record_created.time.value == "2026-12-04"


def test_main_import_fails_validation_without_provenance(tmp_path, caplog):
    output = tmp_path / "dataset.pbtxt"
    args = convert_reaction_smiles.parse_args(
        ["--input", str(REACTIONS_SMI), "--output", str(output)]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_reaction_smiles.main(args)
    assert "use --no-validate to write anyway" in caplog.text
    assert not output.exists()


def test_main_import_no_validate(tmp_path):
    output = tmp_path / "dataset.pb"
    args = convert_reaction_smiles.parse_args(
        ["--input", str(REACTIONS_SMI), "--output", str(output), "--no-validate"]
    )
    convert_reaction_smiles.main(args)
    dataset = datasets.load_dataset(output, as_dataset=True)
    assert len(dataset.reactions) == 3
    assert not dataset.reactions[0].HasField("provenance")


def test_main_import_malformed(tmp_path, caplog):
    path = tmp_path / "bad.smi"
    path.write_text("CC>>CO\nnot a reaction\n")
    args = convert_reaction_smiles.parse_args(
        ["--input", str(path), "--output", str(tmp_path / "dataset.pbtxt")]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_reaction_smiles.main(args)
    assert "line 2" in caplog.text


def test_main_export(tmp_path, caplog):
    dataset_path = tmp_path / "dataset.pbtxt"
    datasets.save_dataset(
        dataset_pb2.Dataset(reactions=[_reaction_with_roles()]), dataset_path
    )
    output = tmp_path / "reactions.smi"
    args = convert_reaction_smiles.parse_args(
        ["--input", str(dataset_path), "--output", str(output)]
    )
    with caplog.at_level(logging.INFO):
        convert_reaction_smiles.main(args)
    assert convert_reaction_smiles.EXPORT_LOSS_NOTE in caplog.text
    assert "Wrote 1 of 1 reaction(s)" in caplog.text
    assert len(output.read_text().splitlines()) == 1


@pytest.mark.parametrize(
    ("input_name", "output_name", "match"),
    [
        ("dataset.pbtxt", "other.pb", r"Exactly one of --input and --output"),
        ("reactions.smi", "reactions.txt", r"--output must be an ORD Dataset"),
        ("missing.smi", "dataset.pb", r"Input file not found"),
        ("reactions.smi", "dataset.parquet.gz", r"Parquet datasets cannot be gzipped"),
        ("dataset.parquet.gz", "reactions.smi", r"Parquet datasets cannot be gzipped"),
    ],
)
def test_main_rejects_paths(tmp_path, caplog, input_name, output_name, match):
    if input_name != "missing.smi":
        datasets.save_dataset(dataset_pb2.Dataset(), tmp_path / "dataset.pbtxt")
        (tmp_path / "reactions.smi").write_text("CC>>CO\n")
        (tmp_path / "dataset.parquet.gz").write_bytes(b"")
    args = convert_reaction_smiles.parse_args(
        ["--input", str(tmp_path / input_name), "--output", str(tmp_path / output_name)]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_reaction_smiles.main(args)
    assert caplog.records
    assert any(re.search(match, record.getMessage()) for record in caplog.records)

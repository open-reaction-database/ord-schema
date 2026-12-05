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

"""Tests for ord_schema.convert.scripts.convert_rxn."""

import logging
import pathlib

import pytest
from rdkit.Chem import rdChemReactions

from ord_schema import datasets, message_helpers
from ord_schema.convert.scripts import convert_reaction_smiles, convert_rxn
from ord_schema.proto import dataset_pb2, reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"
ESTERIFICATION_RXN = TESTDATA / "esterification.rxn"
STEREO_V3000_RXN = TESTDATA / "stereo_v3000.rxn"
REACTIONS_RDF = TESTDATA / "reactions.rdf"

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

ESTERIFICATION_STRUCTURES = {
    (ROLES.REACTANT, "CC(=O)O"),
    (ROLES.REACTANT, "CCO"),
    (ROLES.REAGENT, "O=S(=O)(O)O"),
    (ROLES.PRODUCT, "CCOC(C)=O"),
    (ROLES.PRODUCT, "O"),
}

# Valence 5 on carbon: RDKit reads it but will not sanitize it.
PENTAVALENT_RXN = """$RXN



  1  1
$MOL

  test

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  5  0  0  0  0  0  0
M  END
$MOL

  test

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
"""


def _structures(reaction: reaction_pb2.Reaction) -> set[tuple[int, str]]:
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


def _identifiers(reaction: reaction_pb2.Reaction, details: str) -> list[str]:
    """Returns the values of a reaction's CUSTOM identifiers with ``details``."""
    return [
        identifier.value
        for identifier in reaction.identifiers
        if identifier.type == IDENTIFIER.CUSTOM and identifier.details == details
    ]


# ---------------------------------------------------------------------------
# Import
# ---------------------------------------------------------------------------


def test_reaction_from_rxn_block():
    rxn_block = ESTERIFICATION_RXN.read_text()
    reaction = convert_rxn.reaction_from_rxn_block(rxn_block)
    assert _structures(reaction) == ESTERIFICATION_STRUCTURES
    by_type = {identifier.type: identifier for identifier in reaction.identifiers}
    assert by_type[IDENTIFIER.RDFILE].value == rxn_block
    reaction_smiles = by_type[IDENTIFIER.REACTION_SMILES]
    assert reaction_smiles.is_mapped
    assert "[CH3:1][C:2](=[O:3])[OH:4]" in reaction_smiles.value
    assert _identifiers(reaction, convert_rxn.NAME_DETAILS) == [
        "Fischer esterification"
    ]
    # The reaction SMILES describes the same structures and roles as the components.
    from_identifier = convert_reaction_smiles.reaction_from_line(reaction_smiles.value)
    assert _structures(from_identifier) == ESTERIFICATION_STRUCTURES


def test_reaction_from_rxn_block_v3000_enhanced_stereo():
    reaction = convert_rxn.reaction_from_rxn_block(STEREO_V3000_RXN.read_text())
    assert _structures(reaction) == {
        (ROLES.REACTANT, "CC[C@H](C)O |&1:2|"),
        (ROLES.PRODUCT, "CC[C@H](C)Cl |&1:2|"),
    }
    by_type = {identifier.type: identifier for identifier in reaction.identifiers}
    assert IDENTIFIER.REACTION_CXSMILES in by_type
    assert not by_type[IDENTIFIER.REACTION_CXSMILES].HasField("is_mapped")
    # An empty name line adds no identifier.
    assert not _identifiers(reaction, convert_rxn.NAME_DETAILS)


def test_reaction_from_rxn_block_keeps_unsanitizable(caplog):
    with caplog.at_level(logging.WARNING):
        reaction = convert_rxn.reaction_from_rxn_block(PENTAVALENT_RXN)
    assert "Keeping RXN structures unsanitized" in caplog.text
    (component,) = reaction.inputs["from_rxn_block"].components
    assert component.identifiers[0].value == "[CH5]"


@pytest.mark.parametrize(
    ("rxn_block", "match"),
    [
        ("garbage", r"cannot read RXN block"),
        ("", r"cannot read RXN block"),
        ("$RXN\n\n\n\n  1  1\n$MOL\n", r"cannot read RXN block"),
        ("$RXN\n\n\n\n  0  0\n", r"RXN block has no molecules"),
    ],
)
def test_reaction_from_rxn_block_rejects(rxn_block, match):
    with pytest.raises(ValueError, match=match):
        convert_rxn.reaction_from_rxn_block(rxn_block)


def test_parse_rdfile():
    records = convert_rxn.parse_rdfile(REACTIONS_RDF.read_text())
    assert [record.registry for record in records] == [
        ("$RIREG", "1001"),
        ("$REREG", "CAS-42"),
    ]
    assert records[0].rxn_block == ESTERIFICATION_RXN.read_text()
    data = dict(records[0].data)
    assert data["RXN:VARIATION(1):STDTEXT(1):DATA"] == (
        "Acetic acid and ethanol were heated at reflux\n"
        "with a catalytic amount of sulfuric acid."
    )
    solvent = data["RXN:VARIATION(1):SOLVENT(1):MOL(1)"]
    assert solvent.startswith("$MFMT\n")
    assert solvent.endswith("M  END")
    assert records[1].data[-1] == ("RXN:VARIATION(1):COMMENT", "")


def test_parse_rdfile_without_header():
    text = "$RFMT\n" + ESTERIFICATION_RXN.read_text() + "\n\n"
    (record,) = convert_rxn.parse_rdfile(text)
    assert record.registry is None
    assert record.rxn_block == ESTERIFICATION_RXN.read_text()
    assert record.data == []


@pytest.mark.parametrize(
    ("text", "match"),
    [
        ("$RDFILE 1\n$MFMT\n", r"line 2: molecule records are not reactions"),
        ("$RDFILE 1\n$RFMT\n$DATUM 1\n", r"line 3: \$DATUM without a \$DTYPE"),
        (
            "$RDFILE 1\n$RFMT\n$DTYPE A\n$DATUM 1\n$DATUM 2\n",
            r"line 5: \$DATUM without a \$DTYPE",
        ),
        ("$RDFILE 1\n$DTYPE A\n", r"line 2: \$DTYPE outside a record"),
        ("$RDFILE 1\nstray text\n", r"line 2: unexpected line 'stray text'"),
        ("$RDFILE 1\n$RFMT\n$DTYPE A\nB\n", r"line 4: unexpected line 'B'"),
    ],
)
def test_parse_rdfile_rejects(text, match):
    with pytest.raises(ValueError, match=match):
        convert_rxn.parse_rdfile(text)


def test_read_rxn_file_rxn():
    (reaction,) = convert_rxn.read_rxn_file(ESTERIFICATION_RXN)
    assert _structures(reaction) == ESTERIFICATION_STRUCTURES
    assert not reaction.HasField("provenance")


def test_read_rxn_file_rxn_after_blank_lines(tmp_path):
    path = tmp_path / "padded.rxn"
    path.write_text("\n  \n" + ESTERIFICATION_RXN.read_text())
    (reaction,) = convert_rxn.read_rxn_file(path)
    assert _structures(reaction) == ESTERIFICATION_STRUCTURES
    assert _identifiers(reaction, convert_rxn.NAME_DETAILS) == [
        "Fischer esterification"
    ]


def test_read_rxn_file_rdfile_maps_data():
    esterification, amide = convert_rxn.read_rxn_file(REACTIONS_RDF)
    assert _structures(esterification) == ESTERIFICATION_STRUCTURES
    assert _identifiers(esterification, "RDfile internal registry number") == ["1001"]
    assert _identifiers(amide, "RDfile external registry number") == ["CAS-42"]
    assert _identifiers(amide, convert_rxn.NAME_DETAILS) == ["Amide coupling"]

    # Mapped: DOI, temperature and time with units.
    assert esterification.provenance.doi == "10.5555/ord-schema-fixture"
    setpoint = esterification.conditions.temperature.setpoint
    assert (setpoint.value, setpoint.units) == (78, reaction_pb2.Temperature.CELSIUS)
    reaction_time = esterification.outcomes[0].reaction_time
    assert (reaction_time.value, reaction_time.units) == (4, reaction_pb2.Time.HOUR)
    # Kept: a yield with two products to choose from, free text, an embedded molfile.
    assert dict(esterification.provenance.reaction_metadata) == {
        "RXN:VARIATION(1):YIELD": reaction_pb2.Data(string_value="85%"),
        "RXN:VARIATION(1):STDTEXT(1):DATA": reaction_pb2.Data(
            string_value="Acetic acid and ethanol were heated at reflux\n"
            "with a catalytic amount of sulfuric acid."
        ),
        "RXN:VARIATION(1):SOLVENT(1):MOL(1)": reaction_pb2.Data(
            string_value=dict(
                convert_rxn.parse_rdfile(REACTIONS_RDF.read_text())[0].data
            )["RXN:VARIATION(1):SOLVENT(1):MOL(1)"]
        ),
    }

    # Mapped: the yield of the only product.
    (product,) = amide.outcomes[0].products
    (measurement,) = product.measurements
    assert measurement.type == reaction_pb2.ProductMeasurement.YIELD
    assert measurement.percentage.value == 91
    # Kept: a temperature without units, two times for one home; an empty datum is
    # dropped.
    assert not amide.conditions.HasField("temperature")
    assert not amide.outcomes[0].HasField("reaction_time")
    assert {
        key: data.string_value
        for key, data in amide.provenance.reaction_metadata.items()
    } == {
        "RXN:VARIATION(1):TEMPERATURE": "80",
        "RXN:VARIATION(1):TIME": "1 h",
        "RXN:VARIATION(2):TIME": "2 h",
    }


def test_read_rxn_file_keeps_unmappable_doi_and_duplicate_names(tmp_path):
    path = tmp_path / "data.rdf"
    path.write_text(
        "$RDFILE 1\n$DATM    12/04/26 10:00\n$RFMT\n"
        + ESTERIFICATION_RXN.read_text()
        + "$DTYPE DOI\n$DATUM none given\n"
        + "$DTYPE NOTE\n$DATUM first\n"
        + "$DTYPE NOTE\n$DATUM second\n"
        + "$DTYPE NOTE\n$DATUM third\n"
    )
    (reaction,) = convert_rxn.read_rxn_file(path)
    assert not reaction.provenance.doi
    assert {
        key: data.string_value
        for key, data in reaction.provenance.reaction_metadata.items()
    } == {
        "DOI": "none given",
        "NOTE": "first",
        "NOTE (2)": "second",
        "NOTE (3)": "third",
    }


@pytest.mark.parametrize(
    ("text", "match"),
    [
        ("hello\n", r"not an RXN file or RDfile"),
        ("", r"not an RXN file or RDfile"),
        ("$RXN\n\n\n\n  0  0\n", r"RXN block has no molecules"),
        (
            "$RDFILE 1\n$RFMT $RIREG 7\n$DTYPE A\n$DATUM 1\n",
            r"line 2: record has no RXN block",
        ),
        ("$RDFILE 1\n$RFMT\n$RXN\ngarbage\n", r"line 2: cannot read RXN block"),
        ("$RDFILE 1\n$MFMT\n", r"line 2: molecule records are not reactions"),
    ],
)
def test_read_rxn_file_rejects(tmp_path, text, match):
    path = tmp_path / "bad.rdf"
    path.write_text(text)
    with pytest.raises(ValueError, match=match):
        convert_rxn.read_rxn_file(path)


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------


def test_rxn_block_from_reaction_round_trip():
    reaction = convert_rxn.reaction_from_rxn_block(ESTERIFICATION_RXN.read_text())
    reaction.reaction_id = "ord-0123456789abcdef0123456789abcdef"
    rxn_block = convert_rxn.rxn_block_from_reaction(reaction)
    lines = rxn_block.splitlines()
    assert lines[1] == reaction.reaction_id
    assert lines[4] == "  2  2  1"
    back = convert_rxn.reaction_from_rxn_block(rxn_block)
    assert _structures(back) == ESTERIFICATION_STRUCTURES
    smiles = {
        identifier.value
        for identifier in back.identifiers
        if identifier.type == IDENTIFIER.REACTION_SMILES
    }
    assert smiles == {
        identifier.value
        for identifier in reaction.identifiers
        if identifier.type == IDENTIFIER.REACTION_SMILES
    }


def test_rxn_block_from_reaction_generated():
    reaction = reaction_pb2.Reaction()
    reaction_input = reaction.inputs["mixture"]
    for smiles, role in (
        ("Brc1ccccc1", ROLES.REACTANT),
        ("C1CCOC1", ROLES.SOLVENT),
        ("[Pd]", ROLES.CATALYST),
    ):
        component = reaction_input.components.add(reaction_role=role)
        component.identifiers.add(type="SMILES", value=smiles)
    product = reaction.outcomes.add().products.add(reaction_role=ROLES.PRODUCT)
    product.identifiers.add(type="SMILES", value="c1ccccc1")
    rxn_block = convert_rxn.rxn_block_from_reaction(reaction)
    # No name line without a reaction_id, and no aromatic (query) bonds.
    assert rxn_block.splitlines()[1] == ""
    bond_types = {
        line[6:9].strip()
        for line in rxn_block.splitlines()
        if len(line) == 12 and line[:3].strip().isdigit()
    }
    assert bond_types == {"1", "2"}
    back = convert_rxn.reaction_from_rxn_block(rxn_block)
    assert _structures(back) == {
        (ROLES.REACTANT, "Brc1ccccc1"),
        (ROLES.REAGENT, "C1CCOC1"),
        (ROLES.REAGENT, "[Pd]"),
        (ROLES.PRODUCT, "c1ccccc1"),
    }


def test_rxn_block_from_reaction_without_agents_writes_two_counts():
    reaction = convert_reaction_smiles.reaction_from_line("CC>>CO")
    assert convert_rxn.rxn_block_from_reaction(reaction).splitlines()[4] == "  1  1"


def test_rxn_block_from_reaction_keeps_salt_reactants():
    reaction = convert_reaction_smiles.reaction_from_line(
        "[Na+].[OH-].CC(=O)O>>CC(=O)[O-].[Na+].O |f:0.1,3.4|"
    )
    rdkit_reaction = rdChemReactions.ReactionFromRxnBlock(
        convert_rxn.rxn_block_from_reaction(reaction)
    )
    assert rdkit_reaction.GetNumReactantTemplates() == 2
    assert rdkit_reaction.GetNumProductTemplates() == 2


def test_rxn_block_from_reaction_raises_without_structures():
    with pytest.raises(ValueError, match=r"no valid reactants or products"):
        convert_rxn.rxn_block_from_reaction(reaction_pb2.Reaction())


@pytest.mark.parametrize("name", ["out.rxn", "OUT.RXN"])
def test_write_rxn_file_single(tmp_path, name):
    reaction = convert_rxn.reaction_from_rxn_block(ESTERIFICATION_RXN.read_text())
    path = tmp_path / name
    assert convert_rxn.write_rxn_file([reaction], path) == 1
    assert path.read_text().startswith("$RXN\n")
    (back,) = convert_rxn.read_rxn_file(path)
    assert _structures(back) == ESTERIFICATION_STRUCTURES


@pytest.mark.parametrize("count", [0, 2])
def test_write_rxn_file_single_needs_one_reaction(tmp_path, count):
    reactions = [reaction_pb2.Reaction()] * count
    with pytest.raises(
        ValueError, match=rf"an RXN file holds one reaction, not {count}"
    ):
        convert_rxn.write_rxn_file(reactions, tmp_path / "out.rxn")


def test_write_rxn_file_rdfile_round_trip(tmp_path, caplog):
    reactions = convert_rxn.read_rxn_file(REACTIONS_RDF)
    reactions.insert(1, reaction_pb2.Reaction(reaction_id="ord-empty"))
    path = tmp_path / "out.rdf"
    with caplog.at_level(logging.WARNING):
        assert convert_rxn.write_rxn_file(reactions, path) == 2
    assert "Skipping ord-empty" in caplog.text
    lines = path.read_text().splitlines()
    assert lines[0] == "$RDFILE 1"
    assert lines[1].startswith("$DATM    ")
    assert lines.count("$RFMT") == 2
    back = convert_rxn.read_rxn_file(path)
    assert [_structures(reaction) for reaction in back] == [
        _structures(reactions[0]),
        _structures(reactions[2]),
    ]
    # Data fields are not exported.
    assert not any(reaction.HasField("provenance") for reaction in back)


@pytest.mark.parametrize("name", ["out.rxn", "out.rdf"])
def test_write_rxn_file_keeps_the_previous_file_when_a_write_fails(
    tmp_path, fail_writes_partway, name
):
    reaction = convert_rxn.reaction_from_rxn_block(ESTERIFICATION_RXN.read_text())
    path = tmp_path / name
    path.write_text("previous", encoding="utf-8")
    fail_writes_partway()
    with pytest.raises(OSError, match=r"^disk full$"):
        convert_rxn.write_rxn_file([reaction], path)
    assert path.read_text(encoding="utf-8") == "previous"
    assert list(tmp_path.iterdir()) == [path]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def test_main_import_rdfile_validates(tmp_path):
    output = tmp_path / "dataset.pbtxt"
    args = convert_rxn.parse_args(
        ["--input", str(REACTIONS_RDF), "--output", str(output), *PROVENANCE_ARGS]
    )
    convert_rxn.main(args)
    dataset = datasets.load_dataset(output, as_dataset=True)
    assert len(dataset.reactions) == 2
    provenance = dataset.reactions[0].provenance
    assert provenance.doi == "10.5555/ord-schema-fixture"
    assert provenance.record_created.person.name == "Test Depositor"


def test_main_import_malformed(tmp_path, caplog):
    path = tmp_path / "bad.rdf"
    path.write_text("$RDFILE 1\n$RFMT\n$RXN\ngarbage\n")
    args = convert_rxn.parse_args(
        ["--input", str(path), "--output", str(tmp_path / "dataset.pbtxt")]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_rxn.main(args)
    assert "record at line 2: cannot read RXN block" in caplog.text


def test_main_export(tmp_path, caplog):
    dataset_path = tmp_path / "dataset.pb.gz"
    datasets.save_dataset(
        dataset_pb2.Dataset(reactions=convert_rxn.read_rxn_file(REACTIONS_RDF)),
        dataset_path,
    )
    output = tmp_path / "reactions.rdf"
    args = convert_rxn.parse_args(
        ["--input", str(dataset_path), "--output", str(output)]
    )
    with caplog.at_level(logging.INFO):
        convert_rxn.main(args)
    assert convert_reaction_smiles.EXPORT_LOSS_NOTE in caplog.text
    assert "Wrote 2 of 2 reaction(s)" in caplog.text
    assert len(convert_rxn.read_rxn_file(output)) == 2


def test_main_export_single_rxn_needs_one_reaction(tmp_path, caplog):
    dataset_path = tmp_path / "dataset.pbtxt"
    datasets.save_dataset(
        dataset_pb2.Dataset(reactions=convert_rxn.read_rxn_file(REACTIONS_RDF)),
        dataset_path,
    )
    args = convert_rxn.parse_args(
        ["--input", str(dataset_path), "--output", str(tmp_path / "out.rxn")]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_rxn.main(args)
    assert "an RXN file holds one reaction, not 2" in caplog.text

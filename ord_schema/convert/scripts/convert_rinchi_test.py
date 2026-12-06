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

"""Tests for ord_schema.convert.scripts.convert_rinchi.

Expected values are the worked examples of the RInChI 1.00 technical manual (InChI
Trust, 2017), written as forward reactions.
"""

import csv
import logging
import pathlib

import pytest

from ord_schema import datasets
from ord_schema.convert import rinchi
from ord_schema.convert.scripts import (
    convert_reaction_smiles,
    convert_rinchi,
    convert_rxn,
)
from ord_schema.proto import dataset_pb2, reaction_pb2

TESTDATA = pathlib.Path(__file__).parent / "testdata"

ESTERIFICATION = rinchi.RInChI(
    rinchi="RInChI=1.00.1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)!C2H6O/c1-2-3/h3H,2H2,1H3"
    "<>C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3!H2O/h1H2<>H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/d+",
    long_key="Long-RInChIKey=SA-FUHFF-QTBSBXVTEAMEQO-UHFFFAOYSA-N-"
    "LFQSCWFLJHTTHZ-UHFFFAOYSA-N--XEKOWRVHYACXOJ-UHFFFAOYSA-N-"
    "XLYOFNOQVPJJNP-UHFFFAOYSA-N--QAOWNCQODCNURD-UHFFFAOYSA-N",
    short_key="Short-RInChIKey=SA-FUHFF-JJFIATRHOH-UDXZTNISGZ-QAOWNCQODC-NUHFF-NUHFF-"
    "NUHFF-ZZZ",
    web_key="Web-RInChIKey=SMUHAWIQPXIVCEVKG-NUHFFFADPSCTJSA",
)
RING_OPENING = rinchi.RInChI(
    rinchi="RInChI=1.00.1S/C6H12O/c1-4-6(3)5(2)7-6/h5H,4H2,1-3H3/t5-,6-/m0/s1!H2O/"
    "h1H2/p-1<>C6H14O2/c1-4-6(3,8)5(2)7/h5,7-8H,4H2,1-3H3/t5-,6+/m1/s1/d+",
    long_key="Long-RInChIKey=SA-FUHFF-ZISUZIXPPXXNPC-WDSKDSINSA-N-"
    "XLYOFNOQVPJJNP-UHFFFAOYSA-M--RLWWHEFTJSHFRN-RITPCOANSA-N",
    short_key="Short-RInChIKey=SA-FUHFF-KXNHVTRUIV-RLWWHEFTJS-UHFFFADPSC-MCHCV-NMHYF-"
    "NUHFF-ZZZ",
    web_key="Web-RInChIKey=ZHLKMEWITROQDDAWW-MGWJVGYOGVOSOSA",
)


def _reaction(reaction_smiles: str, reaction_id: str = "") -> reaction_pb2.Reaction:
    """Builds a Reaction from a reaction SMILES."""
    reaction = convert_reaction_smiles.reaction_from_line(reaction_smiles)
    reaction.reaction_id = reaction_id
    return reaction


def _read_table(path: pathlib.Path) -> list[list[str]]:
    """Reads a tab-separated file into rows."""
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.reader(file, delimiter="\t"))


def test_rinchi_from_reaction_rxn_file():
    (reaction,) = convert_rxn.read_rxn_file(TESTDATA / "esterification.rxn")
    assert convert_rinchi.rinchi_from_reaction(reaction) == ESTERIFICATION


def test_rinchi_from_reaction_generated():
    reaction = reaction_pb2.Reaction()
    reaction_input = reaction.inputs["mixture"]
    for smiles, role in (
        ("CC[C@]1(C)O[C@H]1C", reaction_pb2.ReactionRole.REACTANT),
        ("[OH-]", reaction_pb2.ReactionRole.REACTANT),
    ):
        component = reaction_input.components.add(reaction_role=role)
        component.identifiers.add(type="SMILES", value=smiles)
    product = reaction.outcomes.add().products.add(
        reaction_role=reaction_pb2.ReactionRole.PRODUCT
    )
    product.identifiers.add(type="SMILES", value="CC[C@](C)(O)[C@@H](C)O")
    assert convert_rinchi.rinchi_from_reaction(reaction) == RING_OPENING


def test_rinchi_from_reaction_raises_without_structures():
    with pytest.raises(ValueError, match=r"no valid reactants or products"):
        convert_rinchi.rinchi_from_reaction(reaction_pb2.Reaction())


def test_write_rinchi_file(tmp_path, caplog):
    reactions = [
        _reaction("CC(=O)O.CCO>OS(=O)(=O)O>CCOC(C)=O.O", "ord-1"),
        reaction_pb2.Reaction(reaction_id="ord-2"),
        _reaction("CC[C@]1(C)O[C@H]1C.[OH-]>>CC[C@](C)(O)[C@@H](C)O"),
    ]
    path = tmp_path / "rinchis.tsv"
    with caplog.at_level(logging.WARNING):
        assert convert_rinchi.write_rinchi_file(reactions, path) == 2
    assert "Skipping ord-2" in caplog.text
    assert _read_table(path) == [
        list(convert_rinchi.COLUMNS),
        [
            "ord-1",
            ESTERIFICATION.rinchi,
            ESTERIFICATION.long_key,
            ESTERIFICATION.short_key,
            ESTERIFICATION.web_key,
        ],
        [
            "",
            RING_OPENING.rinchi,
            RING_OPENING.long_key,
            RING_OPENING.short_key,
            RING_OPENING.web_key,
        ],
    ]


def test_write_rinchi_file_keeps_the_previous_file_when_a_write_fails(
    tmp_path, fail_writes_partway
):
    reaction = _reaction("CC(=O)O.CCO>OS(=O)(=O)O>CCOC(C)=O.O", "ord-1")
    path = tmp_path / "rinchis.tsv"
    path.write_text("previous", encoding="utf-8")
    fail_writes_partway()
    with pytest.raises(OSError, match=r"^disk full$"):
        convert_rinchi.write_rinchi_file([reaction], path)
    assert path.read_text(encoding="utf-8") == "previous"
    assert list(tmp_path.iterdir()) == [path]


def test_main(tmp_path, caplog):
    dataset_path = tmp_path / "dataset.pb.gz"
    datasets.save_dataset(
        dataset_pb2.Dataset(
            reactions=[_reaction("CC(=O)O.CCO>OS(=O)(=O)O>CCOC(C)=O.O", "ord-1")]
        ),
        dataset_path,
    )
    output = tmp_path / "rinchis.tsv"
    args = convert_rinchi.parse_args(
        ["--input", str(dataset_path), "--output", str(output)]
    )
    with caplog.at_level(logging.INFO):
        convert_rinchi.main(args)
    assert "Wrote 1 of 1 reaction(s)" in caplog.text
    assert _read_table(output)[1][:2] == ["ord-1", ESTERIFICATION.rinchi]


@pytest.mark.parametrize(
    ("name", "message"),
    [
        ("reactions.rxn", "--input must be an ORD Dataset; RInChI is export-only"),
        ("missing.pb", "Input file not found"),
    ],
)
def test_main_rejects_input(tmp_path, caplog, name, message):
    input_path = tmp_path / name
    if name != "missing.pb":
        input_path.write_text((TESTDATA / "esterification.rxn").read_text())
    args = convert_rinchi.parse_args(
        ["--input", str(input_path), "--output", str(tmp_path / "out.tsv")]
    )
    with pytest.raises(SystemExit, match=r"1"):
        convert_rinchi.main(args)
    assert message in caplog.text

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

"""Tests for ord_schema.rinchi.

Expected values come from two sources: the worked examples in the RInChI 1.00 technical
manual (InChI Trust, 2017), and the reference outputs in the test suite of the RInChI
library (github.com/IUPAC-InChI/RInChI, ``src/test``).
"""

import pytest
from rdkit.Chem import rdChemReactions

from ord_schema.convert import rinchi

ACETIC_ACID = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)"
ETHANOL = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
ETHYL_ACETATE = "InChI=1S/C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3"
WATER = "InChI=1S/H2O/h1H2"
SULFURIC_ACID = "InChI=1S/H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)"
OXIRANE = "InChI=1S/C6H12O/c1-4-6(3)5(2)7-6/h5H,4H2,1-3H3/t5-,6-/m0/s1"
HYDROXIDE = "InChI=1S/H2O/h1H2/p-1"
HYDRONIUM = "InChI=1S/H2O/h1H2/p+1"
DIOL = "InChI=1S/C6H14O2/c1-4-6(3,8)5(2)7/h5,7-8H,4H2,1-3H3/t5-,6+/m1/s1"
STYRENE = "InChI=1S/C8H8/c1-2-8-6-4-3-5-7-8/h2-7H,1H2"

ESTERIFICATION = rinchi.RInChI(
    rinchi="RInChI=1.00.1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)!C2H6O/c1-2-3/h3H,2H2,1H3"
    "<>C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3!H2O/h1H2<>H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/d=",
    long_key="Long-RInChIKey=SA-EUHFF-QTBSBXVTEAMEQO-UHFFFAOYSA-N-"
    "LFQSCWFLJHTTHZ-UHFFFAOYSA-N--XEKOWRVHYACXOJ-UHFFFAOYSA-N-"
    "XLYOFNOQVPJJNP-UHFFFAOYSA-N--QAOWNCQODCNURD-UHFFFAOYSA-N",
    short_key="Short-RInChIKey=SA-EUHFF-JJFIATRHOH-UDXZTNISGZ-QAOWNCQODC-NUHFF-NUHFF-"
    "NUHFF-ZZZ",
    web_key="Web-RInChIKey=SMUHAWIQPXIVCEVKG-NUHFFFADPSCTJSA",
)

# A molfile holding one unbonded atom; format it with the atom symbol.
PSEUDO_ATOM_MOLBLOCK = """
  test

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 {symbol:<3} 0  0  0  0  0  0  0  0  0  0  0  0
M  END
"""
EMPTY_MOLBLOCK = """
  test

  0  0  0  0  0  0  0  0  0  0999 V2000
M  END
"""
BONDED_R_MOLBLOCK = """
  test

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 R   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
"""


def _rxn_block(counts: str, *molblocks: str) -> str:
    """Assembles a V2000 RXN block from a counts line and molfiles."""
    return "$RXN\n\n\n\n" + counts + "\n" + "".join(f"$MOL\n{m}" for m in molblocks)


def _rxn_block_from_smiles(reaction_smiles: str) -> str:
    """Writes a reaction SMILES as a V2000 RXN block, agents in a third count."""
    reaction = rdChemReactions.ReactionFromSmarts(reaction_smiles, useSmiles=True)
    return rdChemReactions.ReactionToRxnBlock(
        reaction, separateAgents=bool(reaction.GetNumAgentTemplates())
    )


@pytest.mark.parametrize(
    ("text", "length", "expected"),
    [
        # The first block of an InChIKey hashes its major layers.
        ("C2H4O2/c1-2(3)4/h1H3,(H,3,4)", 14, "QTBSBXVTEAMEQO"),
        # Charge is a major layer; protonation is not.
        ("Na.H2O/h;1H2/q+1;", 14, "HEMHJVSKTPXQMS"),
        ("/", 14, "MOSFIJXAXDLOML"),
        ("", 17, "UHFFFADPSCTJAUYIS"),
        ("", 4, "UHFF"),
    ],
)
def test_inchi_hash(text, length, expected):
    assert rinchi.inchi_hash(text, length) == expected


def test_inchi_hash_rejects_long():
    with pytest.raises(ValueError, match=r"hash length 18 is over 17"):
        rinchi.inchi_hash("", 18)


@pytest.mark.parametrize(
    ("reactants", "products", "agents", "expected"),
    [
        # Manual, reaction 8: esterification, an equilibrium.
        (
            [ETHANOL, ACETIC_ACID],
            [WATER, ETHYL_ACETATE],
            [SULFURIC_ACID],
            ESTERIFICATION,
        ),
        # The same equilibrium drawn the other way round (manual, reactions 1 and 2).
        (
            [WATER, ETHYL_ACETATE],
            [ETHANOL, ACETIC_ACID],
            [SULFURIC_ACID],
            ESTERIFICATION,
        ),
        # Manual, reaction 9: ethanol also an agent.
        (
            [ETHANOL, ACETIC_ACID],
            [WATER, ETHYL_ACETATE],
            [SULFURIC_ACID, ETHANOL],
            rinchi.RInChI(
                rinchi="RInChI=1.00.1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)!C2H6O/c1-2-3/h3H,"
                "2H2,1H3<>C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3!H2O/h1H2<>C2H6O/c1-2-3/h3H,"
                "2H2,1H3!H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/d=",
                long_key="Long-RInChIKey=SA-EUHFF-QTBSBXVTEAMEQO-UHFFFAOYSA-N-"
                "LFQSCWFLJHTTHZ-UHFFFAOYSA-N--XEKOWRVHYACXOJ-UHFFFAOYSA-N-"
                "XLYOFNOQVPJJNP-UHFFFAOYSA-N--LFQSCWFLJHTTHZ-UHFFFAOYSA-N-"
                "QAOWNCQODCNURD-UHFFFAOYSA-N",
                short_key="Short-RInChIKey=SA-EUHFF-JJFIATRHOH-UDXZTNISGZ-UAUFKIWNBD-"
                "NUHFF-NUHFF-NUHFF-ZZZ",
                web_key=ESTERIFICATION.web_key,
            ),
        ),
        # Manual, reaction 10: only acetic acid and ethyl acetate react.
        (
            [ACETIC_ACID],
            [ETHYL_ACETATE],
            [SULFURIC_ACID, WATER, ETHANOL],
            rinchi.RInChI(
                rinchi="RInChI=1.00.1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)<>C4H8O2/c1-3-6-"
                "4(2)5/h3H2,1-2H3<>C2H6O/c1-2-3/h3H,2H2,1H3!H2O/h1H2!H2O4S/c1-"
                "5(2,3)4/h(H2,1,2,3,4)/d=",
                long_key="Long-RInChIKey=SA-EUHFF-QTBSBXVTEAMEQO-UHFFFAOYSA-N--"
                "XEKOWRVHYACXOJ-UHFFFAOYSA-N--LFQSCWFLJHTTHZ-UHFFFAOYSA-N-"
                "XLYOFNOQVPJJNP-UHFFFAOYSA-N-QAOWNCQODCNURD-UHFFFAOYSA-N",
                short_key="Short-RInChIKey=SA-EUHFF-QTBSBXVTEA-XEKOWRVHYA-DNBJJWMYJT-"
                "NUHFF-NUHFF-NUHFF-ZZZ",
                web_key=ESTERIFICATION.web_key,
            ),
        ),
    ],
)
def test_rinchi_from_inchis_equilibrium(reactants, products, agents, expected):
    assert (
        rinchi.rinchi_from_inchis(reactants, products, agents, equilibrium=True)
        == expected
    )


def test_rinchi_from_inchis_protonation_and_stereo():
    # Manual, reaction 4: alkaline ring opening.
    assert rinchi.rinchi_from_inchis([HYDROXIDE, OXIRANE], [DIOL]) == rinchi.RInChI(
        rinchi="RInChI=1.00.1S/C6H12O/c1-4-6(3)5(2)7-6/h5H,4H2,1-3H3/t5-,6-/m0/s1!H2O/"
        "h1H2/p-1<>C6H14O2/c1-4-6(3,8)5(2)7/h5,7-8H,4H2,1-3H3/t5-,6+/m1/s1/d+",
        long_key="Long-RInChIKey=SA-FUHFF-ZISUZIXPPXXNPC-WDSKDSINSA-N-"
        "XLYOFNOQVPJJNP-UHFFFAOYSA-M--RLWWHEFTJSHFRN-RITPCOANSA-N",
        short_key="Short-RInChIKey=SA-FUHFF-KXNHVTRUIV-RLWWHEFTJS-UHFFFADPSC-MCHCV-"
        "NMHYF-NUHFF-ZZZ",
        web_key="Web-RInChIKey=ZHLKMEWITROQDDAWW-MGWJVGYOGVOSOSA",
    )


def test_rinchi_from_inchis_no_structure():
    # Manual, reaction 6: styrene to polystyrene, which has no InChI. The empty
    # product layer sorts first, so the layers swap and the direction reverses.
    assert rinchi.rinchi_from_inchis([STYRENE], [None]) == rinchi.RInChI(
        rinchi="RInChI=1.00.1S/<>C8H8/c1-2-8-6-4-3-5-7-8/h2-7H,1H2/d-/u1-0-0",
        long_key="Long-RInChIKey=SA-BUHFF-MOSFIJXAXDLOML-UHFFFAOYSA-N--"
        "PPBRXRYQALVLMV-UHFFFAOYSA-N",
        short_key="Short-RInChIKey=SA-BUHFF-UHFFFADPSC-PPBRXRYQAL-UHFFFADPSC-NUHFF-"
        "NUHFF-NUHFF-AZZ",
        web_key="Web-RInChIKey=MMBMJDIYKORFMRQKP-NUHFFFADPSCTJSA",
    )


def test_rinchi_from_inchis_empty():
    # Manual, appendix: a reaction with neither reactants nor products.
    assert rinchi.rinchi_from_inchis([], []) == rinchi.RInChI(
        rinchi="RInChI=1.00.1S//d+",
        long_key="Long-RInChIKey=SA-FUHFF",
        short_key="Short-RInChIKey=SA-FUHFF-UHFFFADPSC-UHFFFADPSC-UHFFFADPSC-NUHFF-"
        "NUHFF-NUHFF-ZZZ",
        web_key="Web-RInChIKey=UHFFFADPSCTJAUYIS-NUHFFFADPSCTJSA",
    )


@pytest.mark.parametrize(
    ("inchis", "match"),
    [
        (["InChI=1/CH4/h1H4"], r"not a standard InChI: 'InChI=1/CH4/h1H4'"),
        (["CH4"], r"not a standard InChI: 'CH4'"),
        (["InChI=1S/"], r"not a standard InChI: 'InChI=1S/'"),
        (["InChI=1S/H2O/h1H2/px"], r"unreadable /p layer in 'InChI=1S/H2O/h1H2/px'"),
        (["InChI=1S/ /h"], r"no InChIKey for 'InChI=1S/ /h'"),
        ([None] * 26, r"too many no-structures in one group: 26"),
    ],
)
def test_rinchi_from_inchis_rejects(inchis, match):
    with pytest.raises(ValueError, match=match):
        rinchi.rinchi_from_inchis(inchis, [])


@pytest.mark.parametrize(
    ("ion", "count", "letter"),
    [(HYDRONIUM, 12, "Z"), (HYDRONIUM, 13, "A"), (HYDROXIDE, 14, "A")],
)
def test_rinchi_from_inchis_proton_letter_limit(ion, count, letter):
    # InChIKey writes net protons past 12 either way as A.
    result = rinchi.rinchi_from_inchis([ion] * count, [])
    assert f"-NUHFF-{letter}UHFF-NUHFF-" in result.short_key


@pytest.mark.parametrize(
    ("reaction_smiles", "expected_rinchi", "expected_long_key", "expected_short_key"),
    [
        # RInChI test suite, no_reactants_one_product.rxn.
        (
            ">>OC(=O)CC1=CC=CC=C1",
            "RInChI=1.00.1S/<>C8H8O2/c9-8(10)6-7-4-2-1-3-5-7/h1-5H,6H2,(H,9,10)/d+",
            "Long-RInChIKey=SA-FUHFF---WLJVXDMOQOGPHL-UHFFFAOYSA-N",
            "Short-RInChIKey=SA-FUHFF-UHFFFADPSC-WLJVXDMOQO-UHFFFADPSC-NUHFF-NUHFF-"
            "NUHFF-ZZZ",
        ),
        # RInChI test suite, two_reactants_no_products.rxn.
        (
            "CC(C)C(C)O.OC(=O)CC1=CC=CC=C1>>",
            "RInChI=1.00.1S/<>C5H12O/c1-4(2)5(3)6/h4-6H,1-3H3!C8H8O2/c9-8(10)6-7-4-2-"
            "1-3-5-7/h1-5H,6H2,(H,9,10)/d-",
            "Long-RInChIKey=SA-BUHFF---MXLMTQWGSQIYOW-UHFFFAOYSA-N-"
            "WLJVXDMOQOGPHL-UHFFFAOYSA-N",
            "Short-RInChIKey=SA-BUHFF-UHFFFADPSC-RLJDZPNDNR-UHFFFADPSC-NUHFF-NUHFF-"
            "NUHFF-ZZZ",
        ),
    ],
)
def test_rinchi_from_rxn_block_half_reactions(
    reaction_smiles, expected_rinchi, expected_long_key, expected_short_key
):
    result = rinchi.rinchi_from_rxn_block(_rxn_block_from_smiles(reaction_smiles))
    assert result.rinchi == expected_rinchi
    assert result.long_key == expected_long_key
    assert result.short_key == expected_short_key


def test_rinchi_from_rxn_block_agents():
    rxn_block = _rxn_block_from_smiles("CC(=O)O.CCO>OS(=O)(=O)O>CCOC(C)=O.O")
    assert rxn_block.splitlines()[4] == "  2  2  1"
    assert rinchi.rinchi_from_rxn_block(rxn_block, equilibrium=True) == ESTERIFICATION
    forward = rinchi.rinchi_from_rxn_block(rxn_block)
    assert forward.rinchi == ESTERIFICATION.rinchi.replace("/d=", "/d+")
    assert forward.web_key == ESTERIFICATION.web_key


@pytest.mark.parametrize(
    ("reactant", "product", "no_structures"),
    [
        # Manual: lone R, X, A, and * atoms are no-structures, like an empty molfile.
        (
            PSEUDO_ATOM_MOLBLOCK.format(symbol="R"),
            PSEUDO_ATOM_MOLBLOCK.format(symbol="X"),
            "1-1-0",
        ),
        (EMPTY_MOLBLOCK, PSEUDO_ATOM_MOLBLOCK.format(symbol="A"), "1-1-0"),
        (PSEUDO_ATOM_MOLBLOCK.format(symbol="*"), EMPTY_MOLBLOCK, "1-1-0"),
    ],
)
def test_rinchi_from_rxn_block_no_structures(reactant, product, no_structures):
    result = rinchi.rinchi_from_rxn_block(_rxn_block("  1  1", reactant, product))
    assert result.rinchi == f"RInChI=1.00.1S//d+/u{no_structures}"
    assert result.long_key == (
        "Long-RInChIKey=SA-FUHFF-MOSFIJXAXDLOML-UHFFFAOYSA-N--"
        "MOSFIJXAXDLOML-UHFFFAOYSA-N"
    )
    assert result.short_key == (
        "Short-RInChIKey=SA-FUHFF-UHFFFADPSC-UHFFFADPSC-UHFFFADPSC-NUHFF-NUHFF-"
        "NUHFF-AAZ"
    )


@pytest.mark.parametrize(
    ("rxn_block", "match"),
    [
        ("$MOL\n", r"not an RXN block: the first line must be \$RXN"),
        ("$RXN V3000\n", r"V3000 RXN blocks are not supported"),
        ("$RXN\n\n\n", r"RXN block has no counts line"),
        ("$RXN\n\n\n\n  a  1\n", r"unreadable RXN counts line: '  a  1'"),
        (
            _rxn_block(" -1  2", EMPTY_MOLBLOCK),
            r"negative count in RXN counts line: ' -1  2'",
        ),
        (
            _rxn_block("  1  1 -1", EMPTY_MOLBLOCK),
            r"negative count in RXN counts line: '  1  1 -1'",
        ),
        (
            _rxn_block("  1  1", EMPTY_MOLBLOCK),
            r"RXN counts line gives 2 molecule\(s\), but the block has 1",
        ),
        (
            _rxn_block("  1  0", BONDED_R_MOLBLOCK),
            r"InChI cannot read a molfile",
        ),
        (
            _rxn_block(
                "  1  0", "\n  test\n\n  0  0  0     0  0            999 V3000\n"
            ),
            r"V3000 molfiles are not supported",
        ),
        (
            _rxn_block("  1  0", "\n  test\n\n  x\n"),
            r"unreadable molfile counts line: '  x'",
        ),
    ],
)
def test_rinchi_from_rxn_block_rejects(rxn_block, match):
    with pytest.raises(ValueError, match=match):
        rinchi.rinchi_from_rxn_block(rxn_block)

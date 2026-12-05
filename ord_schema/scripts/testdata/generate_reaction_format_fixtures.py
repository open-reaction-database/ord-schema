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

"""Writes the reaction SMILES, RXN, and RDfile fixtures beside this script.

The fixtures are synthetic: textbook reactions written as reaction SMILES, with
invented conditions and yields. The RDfile's DOI sits under Crossref's 10.5555 test
prefix and is not registered, so it names no paper.

The convert_reaction_smiles and convert_rxn tests read these files. To regenerate them,
run from the repository root::

    uv run python ord_schema/scripts/testdata/generate_reaction_format_fixtures.py

RDKit writes the RXN blocks and the embedded molfile, so another RDKit release may
change their coordinates or header lines.
"""

import pathlib

from rdkit import Chem
from rdkit.Chem import rdChemReactions, rdDepictor

from ord_schema import logging

TESTDATA = pathlib.Path(__file__).parent

ESTERIFICATION_SMILES = (
    "[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>OS(=O)(=O)O>"
    "[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]"
)
AMIDE_COUPLING_SMILES = "OC(=O)c1ccccc1.NCc1ccccc1>CCN(CC)CC>O=C(NCc1ccccc1)c1ccccc1"
STEREO_SMILES = "C[C@H](O)CC>>C[C@H](Cl)CC |&1:1,&2:6|"

# One line per case: atom maps with a title, CXSMILES stereo and fragment groups (a
# salt as one component) with a title, and a plain reaction. The blank line and the
# comment are skipped on reading.
REACTION_SMILES_LINES = (
    "# Reaction SMILES fixtures: mapped, CXSMILES with fragment groups and stereo "
    "groups, plain.",
    f"{ESTERIFICATION_SMILES}\tFischer esterification",
    "",
    "CC(=O)Cl.C[C@H](N)c1ccccc1>[K+].[K+].[O-]C([O-])=O>"
    "CC(=O)N[C@@H](C)c1ccccc1.[K+].[Cl-] |&1:5,f:2.3.4,6.7|\tsalt-groups",
    AMIDE_COUPLING_SMILES,
)


def rxn_block(reaction_smiles: str, name: str, *, v3000: bool = False) -> str:
    """Returns a reaction as a kekulized RXN block with 2D coordinates.

    Args:
        reaction_smiles: Reaction SMILES or CXSMILES; atom maps and stereo groups carry
            over to the block.
        name: Text for the block's name line.
        v3000: If True, write V3000; otherwise V2000, with an agent count on the counts
            line when the reaction has agents.

    Returns:
        The RXN block, ending in a newline.
    """
    reaction = rdChemReactions.ReactionFromSmarts(reaction_smiles, useSmiles=True)
    written = rdChemReactions.ChemicalReaction()
    for add_template, templates in (
        (written.AddReactantTemplate, reaction.GetReactants()),
        (written.AddAgentTemplate, reaction.GetAgents()),
        (written.AddProductTemplate, reaction.GetProducts()),
    ):
        for template in templates:
            molecule = Chem.Mol(template)
            Chem.SanitizeMol(molecule)
            rdDepictor.Compute2DCoords(molecule)
            Chem.Kekulize(molecule, clearAromaticFlags=True)
            add_template(molecule)
    block = rdChemReactions.ReactionToRxnBlock(
        written,
        separateAgents=bool(written.GetNumAgentTemplates()),
        forceV3000=v3000,
    )
    lines = block.split("\n")
    lines[1] = name
    return "\n".join(lines)


def molfile(smiles: str, name: str) -> str:
    """Returns a molecule as a V2000 molfile with 2D coordinates.

    Args:
        smiles: The molecule's SMILES.
        name: Text for the molfile's name line.

    Returns:
        The molfile, without a trailing newline.
    """
    molecule = Chem.MolFromSmiles(smiles)
    molecule.SetProp("_Name", name)
    rdDepictor.Compute2DCoords(molecule)
    return Chem.MolToMolBlock(molecule).rstrip("\n")


def rdfile_data(fields: list[tuple[str, str]]) -> str:
    """Returns the ``$DTYPE`` and ``$DATUM`` lines for RDfile data fields.

    Args:
        fields: (field name, value) pairs in file order. A multi-line value continues
            on the lines after its ``$DATUM``; an empty one writes a bare ``$DATUM``.
    """
    return "".join(
        f"$DTYPE {name}\n$DATUM {value}\n" if value else f"$DTYPE {name}\n$DATUM\n"
        for name, value in fields
    )


def rdfile() -> str:
    """Returns an RDfile of two records that exercise each data field mapping.

    The first record has a registry number, fields that map (temperature and time with
    units, a DOI), a yield that cannot map because there are two products, a
    multi-line text field, and an embedded molfile. The second has a yield that maps to
    its only product, a temperature without units, two times, and an empty field.
    """
    esterification = rdfile_data(
        [
            ("RXN:VARIATION(1):YIELD", "85%"),
            ("RXN:VARIATION(1):TEMPERATURE", "78 C"),
            ("RXN:VARIATION(1):TIME", "4 h"),
            (
                "RXN:VARIATION(1):LITREF(1):DOI",
                "https://doi.org/10.5555/ord-schema-fixture",
            ),
            (
                "RXN:VARIATION(1):STDTEXT(1):DATA",
                "Acetic acid and ethanol were heated at reflux\n"
                "with a catalytic amount of sulfuric acid.",
            ),
            (
                "RXN:VARIATION(1):SOLVENT(1):MOL(1)",
                "$MFMT\n" + molfile("ClCCl", "dichloromethane"),
            ),
        ]
    )
    amide_coupling = rdfile_data(
        [
            ("RXN:VARIATION(1):YIELD", "91"),
            ("RXN:VARIATION(1):TEMPERATURE", "80"),
            ("RXN:VARIATION(1):TIME", "1 h"),
            ("RXN:VARIATION(2):TIME", "2 h"),
            ("RXN:VARIATION(1):COMMENT", ""),
        ]
    )
    return (
        "$RDFILE 1\n$DATM    12/04/26 10:00\n"
        "$RFMT $RIREG 1001\n"
        + rxn_block(ESTERIFICATION_SMILES, "Fischer esterification")
        + esterification
        + "$RFMT $REREG CAS-42\n"
        + rxn_block(AMIDE_COUPLING_SMILES, "Amide coupling")
        + amide_coupling
    )


def main() -> None:
    """Writes each fixture into the directory holding this script."""
    logging.silence_rdkit_logs()
    (TESTDATA / "esterification.rxn").write_text(
        rxn_block(ESTERIFICATION_SMILES, "Fischer esterification")
    )
    (TESTDATA / "stereo_v3000.rxn").write_text(rxn_block(STEREO_SMILES, "", v3000=True))
    (TESTDATA / "reactions.rdf").write_text(rdfile())
    (TESTDATA / "reactions.smi").write_text("\n".join(REACTION_SMILES_LINES) + "\n")


if __name__ == "__main__":
    main()

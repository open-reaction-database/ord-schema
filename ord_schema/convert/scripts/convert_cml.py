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

r"""Converts between CMLReact (CML reactions) and ORD Datasets, in both directions.

CMLReact is the reaction vocabulary of the Chemical Markup Language: Holliday,
Murray-Rust & Rzepa (2006), "Chemical Markup, XML, and the World Wide Web. 6.
CMLReact, an XML Vocabulary for Chemical Reactions," J. Chem. Inf. Model. 46,
145-157, https://doi.org/10.1021/ci0502698. The schema is at
http://www.xml-cml.org/schema/.

Import turns every ``reaction`` element in a document into one ORD Reaction. Export
writes a Dataset as a ``reactionList``. Neither format holds everything the other
does, so each direction logs one warning per reaction naming what it did not carry
over.

Example usage::

    python -m ord_schema.convert.scripts.convert_cml import \
        --input reactions.cml --output reactions.pbtxt \
        --email me@example.com --person-name "Ada Lovelace" \
        --created-date 2024-01-15

    python -m ord_schema.convert.scripts.convert_cml export \
        --input dataset.pbtxt --output dataset.cml
"""

import argparse
import collections
import dataclasses
import pathlib
import re
import sys
import xml.etree.ElementTree as ET
from collections.abc import Iterable, Iterator, Mapping

import numpy as np
from rdkit import Chem, rdBase

import ord_schema
from ord_schema import atomic_io, datasets, message_helpers, units, validations
from ord_schema.logging import get_logger
from ord_schema.proto import dataset_pb2, reaction_pb2

logger = get_logger(__name__)

CML_NAMESPACE = "http://www.xml-cml.org/schema"

# Prefixes declared on an exported document. Units come from the CML SI and non-SI
# unit dictionaries where those have an entry; the dictionaries lack laboratory
# units such as mmol and mL, which take the unit: prefix used by text-mined CML.
_EXPORT_NAMESPACES = {
    "xmlns": CML_NAMESPACE,
    "xmlns:cmlDict": "http://www.xml-cml.org/dictionary/cml/",
    "xmlns:nonSi": "http://www.xml-cml.org/unit/nonSi/",
    "xmlns:si": "http://www.xml-cml.org/unit/si/",
    "xmlns:unit": "http://www.xml-cml.org/unit/",
}

_UNIT_RESOLVER = units.UnitResolver()

# Unit dictionary names that ord_schema.units does not spell, mapped to ones it does.
_UNIT_ALIASES = {
    "degreesc": "°C",
    "kpascal": "kPa",
    "micromol": "µmol",
    "microl": "µL",
    "mm3": "µL",
}

_PERCENT_UNITS = frozenset({"percent", "percentage", "pc", "%"})

_EXPORT_UNITS: dict[type, dict[int, str]] = {
    reaction_pb2.Mass: {
        reaction_pb2.Mass.KILOGRAM: "si:kg",
        reaction_pb2.Mass.GRAM: "nonSi:g",
        reaction_pb2.Mass.MILLIGRAM: "nonSi:mg",
        reaction_pb2.Mass.MICROGRAM: "nonSi:microgram",
    },
    reaction_pb2.Moles: {
        reaction_pb2.Moles.MOLE: "si:mol",
        reaction_pb2.Moles.MILLIMOLE: "unit:mmol",
        reaction_pb2.Moles.MICROMOLE: "nonSi:micromol",
        reaction_pb2.Moles.NANOMOLE: "nonSi:nmol",
    },
    reaction_pb2.Volume: {
        reaction_pb2.Volume.LITER: "nonSi:L",
        reaction_pb2.Volume.MILLILITER: "unit:mL",
        reaction_pb2.Volume.MICROLITER: "unit:uL",
        reaction_pb2.Volume.NANOLITER: "unit:nL",
    },
    reaction_pb2.Temperature: {
        reaction_pb2.Temperature.CELSIUS: "nonSi:degreesC",
        reaction_pb2.Temperature.FAHRENHEIT: "unit:fahrenheit",
        reaction_pb2.Temperature.KELVIN: "si:k",
    },
    reaction_pb2.Time: {
        reaction_pb2.Time.DAY: "nonSi:day",
        reaction_pb2.Time.HOUR: "nonSi:hr",
        reaction_pb2.Time.MINUTE: "nonSi:min",
        reaction_pb2.Time.SECOND: "si:s",
    },
    reaction_pb2.Pressure: {
        reaction_pb2.Pressure.BAR: "nonSi:bar",
        reaction_pb2.Pressure.ATMOSPHERE: "nonSi:atm",
        reaction_pb2.Pressure.PSI: "unit:psi",
        reaction_pb2.Pressure.KPSI: "unit:kpsi",
        reaction_pb2.Pressure.PASCAL: "si:pascal",
        reaction_pb2.Pressure.KILOPASCAL: "nonSi:kPascal",
        reaction_pb2.Pressure.TORR: "unit:torr",
        reaction_pb2.Pressure.MM_HG: "unit:mmHg",
    },
}

_ReactionRole = reaction_pb2.ReactionRole.ReactionRoleType

# CML roles are free text; these are the spellings that name an ORD role, after
# _normalize_key drops any prefix, lowercases, and turns spaces and hyphens into
# underscores.
_ROLES: dict[str, int] = {
    "reactant": reaction_pb2.ReactionRole.REACTANT,
    "reagent": reaction_pb2.ReactionRole.REAGENT,
    "solvent": reaction_pb2.ReactionRole.SOLVENT,
    "catalyst": reaction_pb2.ReactionRole.CATALYST,
    "workup": reaction_pb2.ReactionRole.WORKUP,
    "internal_standard": reaction_pb2.ReactionRole.INTERNAL_STANDARD,
    "internalstandard": reaction_pb2.ReactionRole.INTERNAL_STANDARD,
    "authentic_standard": reaction_pb2.ReactionRole.AUTHENTIC_STANDARD,
    "authenticstandard": reaction_pb2.ReactionRole.AUTHENTIC_STANDARD,
    "product": reaction_pb2.ReactionRole.PRODUCT,
    "byproduct": reaction_pb2.ReactionRole.BYPRODUCT,
    "side_product": reaction_pb2.ReactionRole.SIDE_PRODUCT,
    "sideproduct": reaction_pb2.ReactionRole.SIDE_PRODUCT,
}

_PRODUCT_ROLES = frozenset(
    {
        reaction_pb2.ReactionRole.PRODUCT,
        reaction_pb2.ReactionRole.BYPRODUCT,
        reaction_pb2.ReactionRole.SIDE_PRODUCT,
    }
)
_INPUT_ROLES = frozenset(_ROLES.values()) - _PRODUCT_ROLES

_CompoundIdentifier = reaction_pb2.CompoundIdentifier
_ReactionIdentifier = reaction_pb2.ReactionIdentifier

# Identifier conventions written on export. Types not listed here are written as
# "ord:<type name>", which import reads back.
_COMPOUND_CONVENTIONS = {
    _CompoundIdentifier.SMILES: "daylight:smiles",
    _CompoundIdentifier.CXSMILES: "chemaxon:cxsmiles",
    _CompoundIdentifier.INCHI: "iupac:inchi",
    _CompoundIdentifier.INCHI_KEY: "iupac:inchikey",
    _CompoundIdentifier.CAS_NUMBER: "cas:regno",
    _CompoundIdentifier.PUBCHEM_CID: "pubchem:cid",
    _CompoundIdentifier.CHEMSPIDER_ID: "chemspider:id",
}

_REACTION_CONVENTIONS = {
    _ReactionIdentifier.REACTION_SMILES: "daylight:smiles",
    _ReactionIdentifier.REACTION_CXSMILES: "chemaxon:cxsmiles",
    _ReactionIdentifier.RINCHI: "iupac:rinchi",
    _ReactionIdentifier.RDFILE: "mdl:rdfile",
}

# Identifier types written as a name or under a standard convention, which leave no
# place for details. Other types keep them as a CUSTOM identifier's convention or an
# "ord:" identifier's title.
_COMPOUND_TYPES_WITHOUT_DETAILS = frozenset(_COMPOUND_CONVENTIONS) | {
    _CompoundIdentifier.NAME,
    _CompoundIdentifier.IUPAC_NAME,
}
_REACTION_TYPES_WITHOUT_DETAILS = frozenset(_REACTION_CONVENTIONS) | {
    _ReactionIdentifier.REACTION_TYPE
}

# The conventions export writes, which import reads back whole; "chemspider:id" has
# no part after the colon that names it alone.
_COMPOUND_CONVENTION_TYPES = {
    convention.lower(): identifier_type
    for identifier_type, convention in _COMPOUND_CONVENTIONS.items()
}

# Other conventions are read by the part after the last colon, so "cml:smiles" (the
# NextMove patent files) and "daylight:smiles" both read as SMILES.
_COMPOUND_CONVENTION_NAMES = {
    "smiles": _CompoundIdentifier.SMILES,
    "cxsmiles": _CompoundIdentifier.CXSMILES,
    "inchi": _CompoundIdentifier.INCHI,
    "inchikey": _CompoundIdentifier.INCHI_KEY,
    "cas": _CompoundIdentifier.CAS_NUMBER,
    "regno": _CompoundIdentifier.CAS_NUMBER,
    "cid": _CompoundIdentifier.PUBCHEM_CID,
}

_REACTION_CONVENTION_NAMES = {
    "smiles": _ReactionIdentifier.REACTION_SMILES,
    "cxsmiles": _ReactionIdentifier.REACTION_CXSMILES,
    "rinchi": _ReactionIdentifier.RINCHI,
    "rdfile": _ReactionIdentifier.RDFILE,
}

_STRUCTURAL_IDENTIFIER_TYPES = frozenset(
    {
        _CompoundIdentifier.SMILES,
        _CompoundIdentifier.CXSMILES,
        _CompoundIdentifier.INCHI,
        _CompoundIdentifier.MOLBLOCK,
    }
)

# Identifier types whose values span lines; their text is kept verbatim.
_MULTILINE_IDENTIFIER_TYPES = frozenset(
    {_CompoundIdentifier.MOLBLOCK, _CompoundIdentifier.XYZ}
)

_Texture = reaction_pb2.Texture

# CML stateType values that name an ORD texture. Other stateType values import as a
# CUSTOM texture whose details hold the state, and export from one.
_STATE_TEXTURES = {
    "solid": _Texture.SOLID,
    "liquid": _Texture.LIQUID,
    "gas": _Texture.GAS,
}
_CML_STATES = frozenset(
    {
        "aqueous",
        "gas",
        "glass",
        "liquid",
        "nematic",
        "smectic",
        "solid",
        "solidSolution",
    }
)

# conditionList scalars are identified by dictRef (or title); these local names map
# onto ORD fields.
_TEMPERATURE_KEYS = frozenset({"temp", "temperature"})
_PRESSURE_KEYS = frozenset({"press", "pressure"})
_TIME_KEYS = frozenset({"time", "duration", "reactiontime"})
_PH_KEYS = frozenset({"ph"})

_BOND_TYPES = {
    "1": Chem.BondType.SINGLE,
    "S": Chem.BondType.SINGLE,
    "2": Chem.BondType.DOUBLE,
    "D": Chem.BondType.DOUBLE,
    "3": Chem.BondType.TRIPLE,
    "T": Chem.BondType.TRIPLE,
    "A": Chem.BondType.AROMATIC,
}

_PERIODIC_TABLE = Chem.GetPeriodicTable()
_ELEMENT_SYMBOLS = frozenset(_PERIODIC_TABLE.GetElementSymbol(n) for n in range(1, 119))
_DUMMY_SYMBOLS = frozenset({"R", "Du", "*"})

# Import records an input compound with no amount as unmeasured, with these details,
# and export leaves such an amount out rather than reporting it as lost.
NO_AMOUNT_DETAILS = "amount not reported in CML"

# Export writes reaction_id as the CML id; import reads an id of this form back.
_REACTION_ID_PATTERN = re.compile(r"ord-[0-9a-f]{32}")

# Attributes every CML element may carry that hold no chemistry.
_STRUCTURAL_ATTRIBUTES = frozenset({"id", "convention", "dictRef"})

# Attributes in this namespace (xsi:schemaLocation) direct validators, not readers.
_XSI_NAMESPACE = "http://www.w3.org/2001/XMLSchema-instance"

_AmountMessage = reaction_pb2.Mass | reaction_pb2.Moles | reaction_pb2.Volume


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------


def _local_name(tag: str) -> str:
    """Returns an element tag or attribute name without its namespace."""
    return tag.rsplit("}", 1)[-1]


def _namespace(tag: str) -> str:
    """Returns the namespace URI of a tag or attribute name, or ''."""
    return tag[1:].split("}", 1)[0] if tag.startswith("{") else ""


def _is_cml(tag: str) -> bool:
    """Returns whether a tag is in the CML namespace (or in none)."""
    return _namespace(tag) in ("", CML_NAMESPACE)


def _normalize_key(value: str) -> str:
    """Folds a QName or term to a lookup key: local part, lowercase, underscores."""
    local = value.rsplit(":", 1)[-1].strip().lower()
    return local.replace("-", "_").replace(" ", "_")


def _format_value(value: float) -> str:
    """Formats a proto float with the fewest digits that read back as the same value.

    Unit messages store 32-bit floats, so formatting the widened double would print
    digits the source never had (0.52 reads back as 0.5199999809265137).
    """
    return str(np.float32(value))


def _log_unmapped(label: str, unmapped: collections.Counter, verb: str) -> None:
    """Logs one warning listing what a conversion did not carry over."""
    if not unmapped:
        return
    items = [
        f"{item} (x{count})" if count > 1 else item
        for item, count in sorted(unmapped.items())
    ]
    logger.warning("%s: %s: %s", label, verb, "; ".join(items))


# ---------------------------------------------------------------------------
# CML -> ORD
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class _Document:
    """Document-wide state for an import.

    Attributes:
        prefixes: Namespace URI to the prefix the document declared for it, used to
            name foreign elements in warnings the way the source spells them.
        molecules: Molecule id to every molecule element with content and that id,
            for resolving ``molecule ref="..."``.
    """

    prefixes: Mapping[str, str]
    molecules: dict[str, list[ET.Element]]


@dataclasses.dataclass
class _ReactionState:
    """Per-reaction state for an import.

    Attributes:
        document: The document being read.
        molecules: Molecule id to molecule elements within this reaction, consulted
            before the document-wide table.
        unmapped: What this reaction held that the import did not map, by count.
    """

    document: _Document
    molecules: dict[str, list[ET.Element]]
    unmapped: collections.Counter = dataclasses.field(
        default_factory=collections.Counter
    )

    def note(self, item: str) -> None:
        """Records one unmapped item."""
        self.unmapped[item] += 1

    def display(self, tag: str) -> str:
        """Names a tag or attribute as the source document spells it."""
        local = _local_name(tag)
        namespace = _namespace(tag)
        if namespace in ("", CML_NAMESPACE):
            return local
        prefix = self.document.prefixes.get(namespace)
        return f"{prefix}:{local}" if prefix else tag

    def note_attributes(
        self, element: ET.Element, path: str, known: Iterable[str]
    ) -> None:
        """Records every attribute of ``element`` not in ``known``."""
        allowed = _STRUCTURAL_ATTRIBUTES.union(known)
        for key in element.attrib:
            if key.startswith("xmlns") or key in allowed:
                continue
            if _namespace(key) == _XSI_NAMESPACE:
                continue
            self.note(f"{path}/@{self.display(key)}")


def _molecule_table(root: ET.Element) -> dict[str, list[ET.Element]]:
    """Maps id to every molecule element under ``root`` that has content."""
    table: dict[str, list[ET.Element]] = collections.defaultdict(list)
    for molecule in root.iter():
        if _local_name(molecule.tag) != "molecule" or not _is_cml(molecule.tag):
            continue
        molecule_id = molecule.get("id")
        if molecule_id and (len(molecule) or molecule.get("title")):
            table[molecule_id].append(molecule)
    return table


def _cml_children(element: ET.Element, name: str) -> list[ET.Element]:
    """Returns the CML children of ``element`` with local name ``name``."""
    return [
        child
        for child in element
        if _is_cml(child.tag) and _local_name(child.tag) == name
    ]


def _resolve_reference(ref: str, state: _ReactionState) -> ET.Element | None:
    """Finds the one molecule a ``ref`` names, in the reaction and then the document."""
    for table in (state.molecules, state.document.molecules):
        candidates = table.get(ref, [])
        if len(candidates) == 1:
            return candidates[0]
        if candidates:
            return None  # Ambiguous: several molecules share the id.
    return None


def _add_identifier(
    identifiers: list[reaction_pb2.CompoundIdentifier],
    identifier_type: int,
    value: str,
    details: str = "",
) -> None:
    """Appends an identifier unless one with the same type and value is present."""
    if not value:
        return
    for existing in identifiers:
        if existing.type == identifier_type and existing.value == value:
            return
    identifiers.append(
        reaction_pb2.CompoundIdentifier(
            type=identifier_type, value=value, details=details
        )
    )


def _compound_identifier_type(element: ET.Element, value: str) -> tuple[int, str]:
    """Returns the identifier type for a CML ``identifier`` and the details to keep.

    Args:
        element: The ``identifier`` element.
        value: Its value, used to recognize an InChI with no convention.

    Returns:
        Tuple of the CompoundIdentifier type and, for CUSTOM, the convention.
    """
    convention = element.get("convention") or element.get("dictRef") or ""
    if convention.lower().startswith("ord:"):
        name = convention[4:].upper()
        if name in _CompoundIdentifier.CompoundIdentifierType.DESCRIPTOR.values_by_name:
            return (
                _CompoundIdentifier.CompoundIdentifierType.Value(name),
                element.get("title", ""),
            )
    if convention.lower() in _COMPOUND_CONVENTION_TYPES:
        return _COMPOUND_CONVENTION_TYPES[convention.lower()], ""
    key = _normalize_key(convention)
    if key in _COMPOUND_CONVENTION_NAMES:
        return _COMPOUND_CONVENTION_NAMES[key], ""
    if not convention and value.startswith("InChI="):
        return _CompoundIdentifier.INCHI, ""
    return _CompoundIdentifier.CUSTOM, convention or "CML identifier"


def _identifier_value(element: ET.Element, *, multiline: bool = False) -> str:
    """Returns an identifier's ``value`` attribute, or its text."""
    value = element.get("value")
    if value is not None:
        return value.strip()
    text = element.text or ""
    return text if multiline and "\n" in text.strip("\n") else text.strip()


def _read_identifier(
    element: ET.Element, identifiers: list[reaction_pb2.CompoundIdentifier]
) -> None:
    """Adds the compound identifier a CML ``identifier`` element holds."""
    identifier_type, details = _compound_identifier_type(
        element, _identifier_value(element)
    )
    value = _identifier_value(
        element, multiline=identifier_type in _MULTILINE_IDENTIFIER_TYPES
    )
    _add_identifier(identifiers, identifier_type, value, details)


def _read_name(
    element: ET.Element, identifiers: list[reaction_pb2.CompoundIdentifier]
) -> None:
    """Adds the compound identifier a CML ``name`` element holds."""
    convention = (element.get("convention") or element.get("dictRef") or "").lower()
    if "cas" in convention:
        identifier_type = _CompoundIdentifier.CAS_NUMBER
    elif "iupac" in convention:
        identifier_type = _CompoundIdentifier.IUPAC_NAME
    else:
        identifier_type = _CompoundIdentifier.NAME
    _add_identifier(identifiers, identifier_type, (element.text or "").strip())


def _element_records(
    array: ET.Element, child_name: str, id_attribute: str
) -> list[dict[str, str]]:
    """Returns one attribute dictionary per atom or bond in a CML array.

    CML writes arrays two ways: one child element per atom (``<atom id="a1" .../>``),
    or parallel whitespace-separated attribute lists on the array itself
    (``<atomArray atomID="a1 a2" elementType="C O"/>``).

    Args:
        array: An ``atomArray`` or ``bondArray`` element.
        child_name: "atom" or "bond".
        id_attribute: The array-form attribute that lists ids ("atomID" or
            "bondID"); records name it "id", as the child form does.

    Returns:
        A list of attribute dictionaries.
    """
    children = _cml_children(array, child_name)
    if children:
        return [dict(child.attrib) for child in children]
    columns = {
        ("id" if key == id_attribute else key): value.split()
        for key, value in array.attrib.items()
        if not _namespace(key)
    }
    length = max((len(values) for values in columns.values()), default=0)
    return [
        {key: values[index] for key, values in columns.items() if index < len(values)}
        for index in range(length)
    ]


def _bond_atoms(record: dict[str, str]) -> tuple[str, str] | None:
    """Returns the two atom ids a bond record joins, from either array form."""
    if "atomRefs2" in record:
        refs = record["atomRefs2"].split()
        return (refs[0], refs[1]) if len(refs) == 2 else None
    if "atomRef1" in record and "atomRef2" in record:
        return record["atomRef1"], record["atomRef2"]
    return None


def _mol_from_atom_arrays(
    molecule: ET.Element, state: _ReactionState
) -> Chem.Mol | None:
    """Builds an RDKit Mol from a molecule's atomArray and bondArray.

    Stereochemistry (``atomParity``, ``bondStereo``) is not read.

    Args:
        molecule: A CML ``molecule`` element.
        state: The reaction being read; failures are recorded on it.

    Returns:
        The sanitized Mol without explicit hydrogens, or None if the molecule has no
        atoms or they do not make a valid structure.
    """
    atom_arrays = _cml_children(molecule, "atomArray")
    if not atom_arrays:
        return None
    rwmol = Chem.RWMol()
    indices: dict[str, int] = {}
    hydrogen_counts: dict[int, int] = {}
    try:
        for atom_array in atom_arrays:
            for record in _element_records(atom_array, "atom", "atomID"):
                symbol = record.get("elementType", "")
                if symbol in _DUMMY_SYMBOLS:
                    atom = Chem.Atom(0)
                elif symbol in _ELEMENT_SYMBOLS:
                    atom = Chem.Atom(symbol)
                else:
                    state.note(f"molecule/atomArray (unknown element {symbol!r})")
                    return None
                atom.SetFormalCharge(int(record.get("formalCharge", "0")))
                if "isotopeNumber" in record:
                    atom.SetIsotope(int(record["isotopeNumber"]))
                index = rwmol.AddAtom(atom)
                indices[record.get("id", f"a{index}")] = index
                if "hydrogenCount" in record:
                    hydrogen_counts[index] = int(record["hydrogenCount"])
        for bond_array in _cml_children(molecule, "bondArray"):
            for record in _element_records(bond_array, "bond", "bondID"):
                atoms = _bond_atoms(record)
                bond_type = _BOND_TYPES.get(record.get("order", "1"))
                if atoms is None or bond_type is None or not set(atoms) <= set(indices):
                    state.note("molecule/bondArray (unreadable bond)")
                    return None
                begin, end = indices[atoms[0]], indices[atoms[1]]
                rwmol.AddBond(begin, end, bond_type)
                if bond_type == Chem.BondType.AROMATIC:
                    # RDKit's setters take their flag only positionally.
                    rwmol.GetBondBetweenAtoms(begin, end).SetIsAromatic(True)  # noqa: FBT003
                    rwmol.GetAtomWithIdx(begin).SetIsAromatic(True)  # noqa: FBT003
                    rwmol.GetAtomWithIdx(end).SetIsAromatic(True)  # noqa: FBT003
    except ValueError:
        state.note("molecule/atomArray (non-integer charge, isotope, or H count)")
        return None
    # CML hydrogenCount is the total, counting hydrogens drawn as atoms.
    for index, count in hydrogen_counts.items():
        atom = rwmol.GetAtomWithIdx(index)
        drawn = sum(
            1 for neighbor in atom.GetNeighbors() if neighbor.GetAtomicNum() == 1
        )
        atom.SetNumExplicitHs(max(count - drawn, 0))
        atom.SetNoImplicit(True)  # noqa: FBT003
    mol = rwmol.GetMol()
    try:
        # The failure is reported in the reaction's warning; RDKit's own is noise.
        with rdBase.BlockLogs():
            Chem.SanitizeMol(mol)
    except ValueError:
        state.note("molecule/atomArray (structure does not sanitize)")
        return None
    for element in molecule.iter():
        if _local_name(element.tag) in ("atomParity", "bondStereo"):
            state.note(
                f"molecule/{_local_name(element.tag)} (stereochemistry not read)"
            )
    return Chem.RemoveHs(mol)


def _read_molecule(
    molecule: ET.Element,
    identifiers: list[reaction_pb2.CompoundIdentifier],
    state: _ReactionState,
) -> str | None:
    """Adds the identifiers a CML ``molecule`` element holds.

    Args:
        molecule: The molecule element, possibly only a ``ref`` to another.
        identifiers: Identifiers collected so far for the compound.
        state: The reaction being read.

    Returns:
        The ``ref`` if it names no unique molecule, so the caller can fall back to
        it as a name; otherwise None.
    """
    ref = molecule.get("ref")
    if ref and not len(molecule):
        # A title beside the reference names the compound too.
        _add_identifier(
            identifiers, _CompoundIdentifier.NAME, molecule.get("title", "")
        )
        resolved = _resolve_reference(ref, state)
        if resolved is None:
            state.note(f"molecule/@ref {ref!r} (no unique molecule with that id)")
            return ref
        molecule = resolved
    # formalCharge restates the structure's charge; a singlet is the default.
    state.note_attributes(
        molecule, "molecule", ("ref", "title", "formalCharge", "spinMultiplicity")
    )
    multiplicity = molecule.get("spinMultiplicity", "1").strip()
    if multiplicity != "1":
        state.note(f"molecule/@spinMultiplicity {multiplicity!r}")
    if molecule.get("title"):
        _add_identifier(
            identifiers, _CompoundIdentifier.NAME, molecule.get("title", "")
        )
    for child in molecule:
        name = _local_name(child.tag) if _is_cml(child.tag) else ""
        if name == "name":
            _read_name(child, identifiers)
        elif name == "identifier":
            _read_identifier(child, identifiers)
        elif name in ("atomArray", "bondArray"):
            continue  # Read together below.
        else:
            state.note(f"molecule/{state.display(child.tag)}")
    if any(
        identifier.type in _STRUCTURAL_IDENTIFIER_TYPES for identifier in identifiers
    ):
        return None
    mol = _mol_from_atom_arrays(molecule, state)
    if mol is not None:
        _add_identifier(identifiers, _CompoundIdentifier.SMILES, Chem.MolToSmiles(mol))
    return None


@dataclasses.dataclass(frozen=True)
class _Percentage:
    """A CML amount in percent, which on a product is a yield."""

    value: float


def _read_amount(
    element: ET.Element, state: _ReactionState, path: str
) -> _AmountMessage | _Percentage | None:
    """Reads a CML ``amount``.

    The value is the element text. Units come from the ``units`` attribute (a QName
    whose local part names a unit) or, failing that, from the text itself, as in
    "2.42 mmol" in the NextMove patent files.

    Args:
        element: The ``amount`` element.
        state: The reaction being read.
        path: Where the amount sits, for warnings.

    Returns:
        A Mass, Moles, or Volume message; a _Percentage; or None if the amount is
        none of those.
    """
    state.note_attributes(element, f"{path}/amount", ("units", "title"))
    text = (element.text or "").strip()
    unit = _normalize_key(element.get("units", ""))
    if unit in _PERCENT_UNITS or (not unit and text.endswith("%")):
        try:
            return _Percentage(float(text.rstrip("%").strip()))
        except ValueError:
            state.note(f"{path}/amount {text!r} (not a number)")
            return None
    if unit:
        units_text = element.get("units", "").rsplit(":", 1)[-1]
        text = f"{text} {_UNIT_ALIASES.get(unit, units_text)}"
    try:
        message = _UNIT_RESOLVER.resolve(text)
    except (KeyError, ValueError):
        state.note(f"{path}/amount {text!r} (unreadable value or units)")
        return None
    if not isinstance(
        message, reaction_pb2.Mass | reaction_pb2.Moles | reaction_pb2.Volume
    ):
        state.note(f"{path}/amount {text!r} (not a mass, moles, or volume)")
        return None
    return message


def _set_amount(amount: reaction_pb2.Amount, message: _AmountMessage) -> None:
    """Sets the Amount oneof field that matches ``message``'s type."""
    if isinstance(message, reaction_pb2.Mass):
        amount.mass.CopyFrom(message)
    elif isinstance(message, reaction_pb2.Moles):
        amount.moles.CopyFrom(message)
    else:
        amount.volume.CopyFrom(message)


def _read_state(element: ET.Element, texture: reaction_pb2.Texture) -> None:
    """Sets a texture from a CML ``state`` attribute."""
    state = element.get("state")
    if not state:
        return
    texture.type = _STATE_TEXTURES.get(state, _Texture.CUSTOM)
    if texture.type == _Texture.CUSTOM:
        texture.details = state


def _role(
    element: ET.Element, default: int, allowed: frozenset[int], state: _ReactionState
) -> int:
    """Returns the ORD role a CML ``role`` attribute names, or ``default``."""
    raw = element.get("role")
    if not raw:
        return default
    role = _ROLES.get(_normalize_key(raw))
    if role is None or role not in allowed:
        name = _ReactionRole.Name(default)
        state.note(f"{_local_name(element.tag)}/@role {raw!r} (recorded as {name})")
        return default
    return role


def _participant_identifiers(
    participant: ET.Element, state: _ReactionState
) -> list[reaction_pb2.CompoundIdentifier]:
    """Collects identifiers from a participant and its molecule.

    The NextMove patent files put ``identifier`` beside the molecule rather than in
    it, so both places are read. A participant ``ref`` with no molecule names one.
    A participant with no identifiers at all is named by its title, or failing that
    by the ``ref`` that resolved to nothing.

    Args:
        participant: A reactant, product, spectator, or substance element.
        state: The reaction being read.

    Returns:
        The compound identifiers, without duplicates.
    """
    identifiers: list[reaction_pb2.CompoundIdentifier] = []
    molecules = _cml_children(participant, "molecule")
    if not molecules and participant.get("ref"):
        molecules = [ET.Element("molecule", ref=participant.get("ref", ""))]
    unresolved = [
        _read_molecule(molecule, identifiers, state) for molecule in molecules
    ]
    for child in participant:
        if not _is_cml(child.tag):
            continue
        name = _local_name(child.tag)
        if name == "identifier":
            _read_identifier(child, identifiers)
        elif name == "name":
            _read_name(child, identifiers)
    fallback = participant.get("title") or next(filter(None, unresolved), None)
    if fallback and not identifiers:
        _add_identifier(identifiers, _CompoundIdentifier.NAME, fallback)
    return identifiers


def _note_participant_children(participant: ET.Element, state: _ReactionState) -> None:
    """Records children of a participant that the import does not read."""
    allowed = ("molecule", "identifier", "name", "amount")
    tag = _local_name(participant.tag)
    for child in participant:
        if not (_is_cml(child.tag) and _local_name(child.tag) in allowed):
            state.note(f"{tag}/{state.display(child.tag)}")


def _note_count(participant: ET.Element, state: _ReactionState) -> None:
    """Records a stoichiometric count other than one, which ORD has no field for."""
    count = participant.get("count")
    if count is not None and count.strip() not in ("1", "1.0"):
        state.note(f"{_local_name(participant.tag)}/@count {count!r}")


def _read_input_compound(
    participant: ET.Element, default_role: int, state: _ReactionState
) -> reaction_pb2.Compound:
    """Converts a reactant, spectator, or substance to an input Compound.

    ORD holds one amount per compound. The first mass or volume is kept, or the first
    moles if there is neither; every other amount is recorded as unmapped.
    parse_uspto also prefers a mass or volume to moles.

    Args:
        participant: The CML element.
        default_role: The ORD role when the element names none.
        state: The reaction being read.

    Returns:
        The Compound.
    """
    tag = _local_name(participant.tag)
    state.note_attributes(participant, tag, ("title", "role", "ref", "count", "state"))
    _note_count(participant, state)
    _note_participant_children(participant, state)
    compound = reaction_pb2.Compound(
        identifiers=_participant_identifiers(participant, state),
        reaction_role=_role(participant, default_role, _INPUT_ROLES, state),
    )
    _read_state(participant, compound.texture)
    amounts: list[tuple[str, _AmountMessage]] = []
    for element in _cml_children(participant, "amount"):
        text = (element.text or "").strip()
        amount = _read_amount(element, state, tag)
        if isinstance(amount, _Percentage):
            state.note(f"{tag}/amount {text!r} (percentage on an input)")
        elif amount is not None:
            amounts.append((text, amount))
    measured = [
        index
        for index, (_, amount) in enumerate(amounts)
        if not isinstance(amount, reaction_pb2.Moles)
    ]
    kept = measured[0] if measured else 0
    for index, (text, amount) in enumerate(amounts):
        if index == kept:
            _set_amount(compound.amount, amount)
        else:
            state.note(f"{tag}/amount {text!r} (one amount per compound)")
    if not compound.amount.WhichOneof("kind"):
        compound.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CUSTOM
        compound.amount.unmeasured.details = NO_AMOUNT_DETAILS
    return compound


def _read_product(
    participant: ET.Element, state: _ReactionState
) -> reaction_pb2.ProductCompound:
    """Converts a CML ``product`` to a ProductCompound.

    Each mass, moles, or volume becomes an AMOUNT measurement and each percentage a
    YIELD measurement.

    Args:
        participant: The ``product`` element.
        state: The reaction being read.

    Returns:
        The ProductCompound.
    """
    state.note_attributes(
        participant, "product", ("title", "role", "ref", "count", "state")
    )
    _note_count(participant, state)
    _note_participant_children(participant, state)
    product = reaction_pb2.ProductCompound(
        identifiers=_participant_identifiers(participant, state),
        reaction_role=_role(
            participant, reaction_pb2.ReactionRole.PRODUCT, _PRODUCT_ROLES, state
        ),
    )
    _read_state(participant, product.texture)
    for element in _cml_children(participant, "amount"):
        amount = _read_amount(element, state, "product")
        if amount is None:
            continue
        measurement = product.measurements.add()
        if isinstance(amount, _Percentage):
            measurement.type = reaction_pb2.ProductMeasurement.YIELD
            measurement.percentage.value = amount.value
        else:
            measurement.type = reaction_pb2.ProductMeasurement.AMOUNT
            _set_amount(measurement.amount, amount)
    return product


def _input_name(
    participant: ET.Element, compound: reaction_pb2.Compound, fallback: str
) -> str:
    """Names a ReactionInput after its element's title, compound name, or id."""
    if participant.get("title"):
        return participant.get("title", "")
    for identifier in compound.identifiers:
        if identifier.type in (
            _CompoundIdentifier.NAME,
            _CompoundIdentifier.IUPAC_NAME,
        ):
            return identifier.value
    return participant.get("id") or fallback


def _add_input(
    reaction: reaction_pb2.Reaction,
    name: str,
    components: Iterable[reaction_pb2.Compound],
) -> None:
    """Adds a ReactionInput under ``name``, suffixing it to keep keys unique."""
    key = name
    suffix = 2
    while key in reaction.inputs:
        key = f"{name} ({suffix})"
        suffix += 1
    reaction.inputs[key].components.extend(components)


def _list_role(
    substance_list: ET.Element, inherited: int, state: _ReactionState
) -> int:
    """Returns the role a substanceList gives substances that name none."""
    state.note_attributes(substance_list, "substanceList", ("title", "type", "role"))
    return _role(substance_list, inherited, _INPUT_ROLES, state)


def _flatten_substances(
    substance_list: ET.Element, inherited_role: int, state: _ReactionState
) -> list[reaction_pb2.Compound]:
    """Converts every substance in a substanceList, nested lists included."""
    role = _list_role(substance_list, inherited_role, state)
    components = []
    for child in substance_list:
        name = _local_name(child.tag) if _is_cml(child.tag) else ""
        if name == "substance":
            components.append(_read_input_compound(child, role, state))
        elif name == "substanceList":
            components.extend(_flatten_substances(child, role, state))
        elif name == "amount":
            text = (child.text or "").strip()
            state.note(f"substanceList/amount {text!r} (amount of a mixture)")
        else:
            state.note(f"substanceList/{state.display(child.tag)}")
    return components


def _read_substance_list(
    substance_list: ET.Element, reaction: reaction_pb2.Reaction, state: _ReactionState
) -> None:
    """Adds inputs for a reaction-level substanceList.

    A list typed as a solution or mixture, or one that carries its own amount, is one
    ReactionInput. Otherwise each substance is its own input, and each nested list is
    one input.

    Args:
        substance_list: A ``substanceList`` that is a child of the reaction.
        reaction: The Reaction being built.
        state: The reaction being read.
    """
    reagent = reaction_pb2.ReactionRole.REAGENT
    is_mixture = substance_list.get("type") in ("solution", "mixture") or bool(
        _cml_children(substance_list, "amount")
    )
    if is_mixture:
        name = substance_list.get("title") or substance_list.get("id") or "mixture"
        _add_input(reaction, name, _flatten_substances(substance_list, reagent, state))
        return
    role = _list_role(substance_list, reagent, state)
    for child in substance_list:
        tag = _local_name(child.tag) if _is_cml(child.tag) else ""
        if tag == "substance":
            compound = _read_input_compound(child, role, state)
            _add_input(reaction, _input_name(child, compound, "substance"), [compound])
        elif tag == "substanceList":
            name = child.get("title") or child.get("id") or "mixture"
            _add_input(reaction, name, _flatten_substances(child, role, state))
        else:
            state.note(f"substanceList/{state.display(child.tag)}")


def _read_participants(
    container: ET.Element,
    participant_name: str,
    default_role: int,
    reaction: reaction_pb2.Reaction,
    state: _ReactionState,
) -> None:
    """Adds one ReactionInput per reactant or spectator in a list, nested lists too."""
    list_name = _local_name(container.tag)
    state.note_attributes(container, list_name, ("title",))
    for child in container:
        tag = _local_name(child.tag) if _is_cml(child.tag) else ""
        if tag == participant_name:
            compound = _read_input_compound(child, default_role, state)
            _add_input(
                reaction, _input_name(child, compound, participant_name), [compound]
            )
        elif tag == list_name:
            _read_participants(child, participant_name, default_role, reaction, state)
        else:
            state.note(f"{list_name}/{state.display(child.tag)}")


def _read_products(
    product_list: ET.Element,
    outcome: reaction_pb2.ReactionOutcome,
    state: _ReactionState,
) -> None:
    """Adds every product in a productList, nested lists included, to one outcome."""
    state.note_attributes(product_list, "productList", ("title",))
    for child in product_list:
        tag = _local_name(child.tag) if _is_cml(child.tag) else ""
        if tag == "product":
            outcome.products.append(_read_product(child, state))
        elif tag == "productList":
            _read_products(child, outcome, state)
        else:
            state.note(f"productList/{state.display(child.tag)}")


def _scalar_text(scalar: ET.Element) -> str:
    """Formats a condition scalar as "key: value units" for conditions.details."""
    key = scalar.get("dictRef") or scalar.get("title") or _local_name(scalar.tag)
    units_text = scalar.get("units", "").rsplit(":", 1)[-1]
    return f"{key}: {(scalar.text or '').strip()} {units_text}".strip()


def _resolve_scalar(scalar: ET.Element) -> ord_schema.UnitMessage | None:
    """Resolves a scalar's value and units to a unit message, or None."""
    unit = scalar.get("units", "")
    unit_text = _UNIT_ALIASES.get(_normalize_key(unit), unit.rsplit(":", 1)[-1])
    try:
        message = _UNIT_RESOLVER.resolve(f"{(scalar.text or '').strip()} {unit_text}")
    except (KeyError, ValueError):
        return None
    error = scalar.get("errorValue")
    if error:
        try:
            message.precision = float(error)
        except ValueError:
            return None
    return message


def _read_conditions(
    condition_list: ET.Element, reaction: reaction_pb2.Reaction, state: _ReactionState
) -> None:
    """Maps a conditionList onto ReactionConditions and the reaction time.

    Scalars for temperature, pressure, time, and pH (by dictRef or title) become
    structured fields. Anything else is kept as a line of conditions.details and also
    recorded as unmapped.

    Args:
        condition_list: The ``conditionList`` element.
        reaction: The Reaction being built.
        state: The reaction being read.
    """
    state.note_attributes(condition_list, "conditionList", ("title",))
    conditions = reaction.conditions
    details = []
    for child in condition_list:
        tag = _local_name(child.tag) if _is_cml(child.tag) else ""
        if tag in ("description", "name"):
            details.append((child.text or "").strip())
            continue
        if tag != "scalar":
            state.note(f"conditionList/{state.display(child.tag)}")
            continue
        state.note_attributes(
            child, "conditionList/scalar", ("title", "units", "errorValue", "dataType")
        )
        key = _normalize_key(child.get("dictRef") or child.get("title") or "")
        message = _resolve_scalar(child)
        if (
            key in _TEMPERATURE_KEYS
            and isinstance(message, reaction_pb2.Temperature)
            and not conditions.temperature.HasField("setpoint")
        ):
            conditions.temperature.setpoint.CopyFrom(message)
        elif (
            key in _PRESSURE_KEYS
            and isinstance(message, reaction_pb2.Pressure)
            and not conditions.pressure.HasField("setpoint")
        ):
            conditions.pressure.setpoint.CopyFrom(message)
        elif key in _TIME_KEYS and isinstance(message, reaction_pb2.Time):
            outcome = (
                reaction.outcomes[0] if reaction.outcomes else reaction.outcomes.add()
            )
            if outcome.HasField("reaction_time"):
                details.append(_scalar_text(child))
                state.note(
                    f"conditionList/scalar {_scalar_text(child)!r} (kept in details)"
                )
            else:
                outcome.reaction_time.CopyFrom(message)
        elif key in _PH_KEYS and not conditions.HasField("ph"):
            try:
                conditions.ph = float((child.text or "").strip())
            except ValueError:
                details.append(_scalar_text(child))
                state.note(
                    f"conditionList/scalar {_scalar_text(child)!r} (kept in details)"
                )
        else:
            details.append(_scalar_text(child))
            state.note(
                f"conditionList/scalar {_scalar_text(child)!r} (kept in details)"
            )
    if details:
        existing = [conditions.details] if conditions.details else []
        conditions.details = "; ".join(existing + [line for line in details if line])


def _read_reaction_identifier(
    element: ET.Element, reaction: reaction_pb2.Reaction
) -> None:
    """Adds the ReactionIdentifier a reaction-level ``identifier`` holds."""
    convention = element.get("convention") or element.get("dictRef") or ""
    value = _identifier_value(element, multiline=True)
    if not value:
        return
    if convention.lower().startswith("ord:"):
        name = convention[4:].upper()
        if name in _ReactionIdentifier.ReactionIdentifierType.DESCRIPTOR.values_by_name:
            reaction.identifiers.add(
                type=_ReactionIdentifier.ReactionIdentifierType.Value(name),
                value=value,
                details=element.get("title", ""),
            )
            return
    identifier_type = _REACTION_CONVENTION_NAMES.get(_normalize_key(convention))
    if identifier_type is None:
        reaction.identifiers.add(
            type=_ReactionIdentifier.CUSTOM,
            value=value,
            details=convention or "CML identifier",
        )
    else:
        reaction.identifiers.add(type=identifier_type, value=value.strip())


def _read_yield(
    element: ET.Element, reaction: reaction_pb2.Reaction, state: _ReactionState
) -> None:
    """Applies a reaction ``yield`` attribute (a fraction) to the sole product."""
    raw = element.get("yield")
    if raw is None:
        return
    try:
        fraction = float(raw)
    except ValueError:
        state.note(f"reaction/@yield {raw!r} (not a number)")
        return
    products = [
        product for outcome in reaction.outcomes for product in outcome.products
    ]
    if len(products) != 1 or any(
        measurement.type == reaction_pb2.ProductMeasurement.YIELD
        for measurement in products[0].measurements
    ):
        state.note(f"reaction/@yield {raw!r} (no single product without a yield)")
        return
    products[0].measurements.add(
        type=reaction_pb2.ProductMeasurement.YIELD, percentage={"value": fraction * 100}
    )


def _reaction_from_element(
    element: ET.Element, document: _Document
) -> tuple[reaction_pb2.Reaction, collections.Counter]:
    """Converts one CML ``reaction`` element to an ORD Reaction.

    Args:
        element: The ``reaction`` element.
        document: The document it came from.

    Returns:
        Tuple of the Reaction and the counts of what was not mapped.
    """
    state = _ReactionState(document=document, molecules=_molecule_table(element))
    state.note_attributes(element, "reaction", ("yield",))
    reaction = reaction_pb2.Reaction()
    if _REACTION_ID_PATTERN.fullmatch(element.get("id", "")):
        reaction.reaction_id = element.get("id", "")
    reagent = reaction_pb2.ReactionRole.REAGENT
    for child in element:
        tag = _local_name(child.tag) if _is_cml(child.tag) else ""
        if tag == "reactantList":
            _read_participants(
                child, "reactant", reaction_pb2.ReactionRole.REACTANT, reaction, state
            )
        elif tag == "spectatorList":
            _read_participants(child, "spectator", reagent, reaction, state)
        elif tag == "substanceList":
            _read_substance_list(child, reaction, state)
        elif tag in ("reactant", "spectator", "substance"):
            default = (
                reaction_pb2.ReactionRole.REACTANT if tag == "reactant" else reagent
            )
            compound = _read_input_compound(child, default, state)
            _add_input(reaction, _input_name(child, compound, tag), [compound])
        elif tag == "productList":
            outcome = (
                reaction.outcomes[0] if reaction.outcomes else reaction.outcomes.add()
            )
            _read_products(child, outcome, state)
        elif tag == "product":
            outcome = (
                reaction.outcomes[0] if reaction.outcomes else reaction.outcomes.add()
            )
            outcome.products.append(_read_product(child, state))
        elif tag == "conditionList":
            _read_conditions(child, reaction, state)
        elif tag == "identifier":
            _read_reaction_identifier(child, reaction)
        elif tag == "name":
            text = (child.text or "").strip()
            if text:
                reaction.identifiers.add(
                    type=_ReactionIdentifier.REACTION_TYPE, value=text
                )
        elif tag == "description":
            text = (child.text or "").strip()
            notes = reaction.notes
            notes.procedure_details = "\n".join(
                filter(None, [notes.procedure_details, text])
            )
        else:
            state.note(f"reaction/{state.display(child.tag)}")
    _read_yield(element, reaction, state)
    return reaction, state.unmapped


def _reaction_elements(root: ET.Element) -> Iterator[ET.Element]:
    """Yields every CML ``reaction`` element in document order, nested ones included."""
    for element in root.iter():
        if _local_name(element.tag) == "reaction" and _is_cml(element.tag):
            yield element


def cml_to_reactions(
    root: ET.Element, prefixes: Mapping[str, str] | None = None
) -> list[reaction_pb2.Reaction]:
    """Converts every CML ``reaction`` under ``root`` to an ORD Reaction.

    Steps of a reactionScheme or reactionStepList become separate reactions; how
    they relate is not kept. What a reaction holds that ORD cannot take is logged in
    one warning per reaction.

    Args:
        root: Root element of a parsed CML document (or any element containing
            reactions).
        prefixes: Namespace URI to declared prefix, for naming foreign elements in
            warnings; see :func:`read_cml`.

    Returns:
        The Reactions, in document order. A reaction is not validated, and import
        often produces skeletons that need more detail before they validate.
    """
    document = _Document(prefixes=prefixes or {}, molecules=_molecule_table(root))
    if any(
        _local_name(element.tag) in ("reactionScheme", "reactionStepList")
        for element in root.iter()
    ):
        logger.warning(
            "Steps of a reactionScheme or reactionStepList are read as separate "
            "reactions; their order and grouping are not kept."
        )
    reactions = []
    for index, element in enumerate(_reaction_elements(root)):
        reaction, unmapped = _reaction_from_element(element, document)
        label = f"CML reaction {index}"
        if element.get("id"):
            label += f" (id {element.get('id')!r})"
        _log_unmapped(label, unmapped, "not mapped")
        reactions.append(reaction)
    return reactions


def read_cml(input_path: pathlib.Path) -> tuple[ET.Element, dict[str, str]]:
    """Parses a CML file, keeping the namespace prefixes it declares.

    Args:
        input_path: Path to the CML file.

    Returns:
        Tuple of the root element and a map from namespace URI to the first prefix
        the document declared for it.

    Raises:
        ET.ParseError: If the file is not well-formed XML.
    """
    prefixes: dict[str, str] = {}
    root = None
    events = ET.iterparse(input_path, events=("start-ns", "start"))  # noqa: S314  (parses user-supplied CML; defusedxml is not a dependency)
    for _, item in events:
        if isinstance(item, ET.Element):
            # The first start event is the root, which is complete once parsing ends.
            root = item if root is None else root
        else:
            prefix, uri = item
            prefixes.setdefault(uri, prefix)
    if root is None:
        raise ET.ParseError(f"no root element in {input_path}")
    return root, prefixes


def cml_to_dataset(
    input_path: pathlib.Path,
    *,
    name: str = "",
    description: str = "",
    username: str = "",
    person_name: str = "",
    orcid: str = "",
    email: str = "",
    created_date: str = "",
) -> dataset_pb2.Dataset:
    """Reads a CML file into an ORD Dataset.

    CML records no provenance, so the depositor flags supply record_created on every
    reaction; ORD validation requires a person with an email and a time there.

    Args:
        input_path: Path to the CML file.
        name: Dataset name; defaults to the title of a root ``reactionList``.
        description: Dataset description; defaults to a root ``reactionList``'s
            ``description``.
        username: Depositor username for record_created.person.
        person_name: Depositor display name for record_created.person.
        orcid: Depositor ORCID iD for record_created.person.
        email: Depositor email for record_created.person.
        created_date: record_created.time (e.g. 2024-01-15).

    Returns:
        The Dataset.

    Raises:
        SystemExit: If the file is missing or not well-formed XML.
    """
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    try:
        root, prefixes = read_cml(input_path)
    except ET.ParseError:
        logger.exception("Failed to parse XML: %s", input_path)
        sys.exit(1)
    reactions = cml_to_reactions(root, prefixes)
    if not reactions:
        logger.warning("No CML reaction elements found in %s", input_path)
    person = reaction_pb2.Person(
        username=username, name=person_name, orcid=orcid, email=email
    )
    for reaction in reactions:
        if person.ListFields():
            reaction.provenance.record_created.person.CopyFrom(person)
        if created_date:
            reaction.provenance.record_created.time.value = created_date
    is_list = _local_name(root.tag) == "reactionList"
    root_description = ""
    if is_list:
        root_description = " ".join(
            (element.text or "").strip()
            for element in _cml_children(root, "description")
        )
    return dataset_pb2.Dataset(
        name=name or (root.get("title", "") if is_list else ""),
        description=description or root_description,
        reactions=reactions,
    )


# ---------------------------------------------------------------------------
# ORD -> CML
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class _ExportState:
    """Per-reaction state for an export.

    Attributes:
        molecule_ids: Counter shared across the document so molecule ids are unique.
        unmapped: What the reaction held that CML did not take, by count.
    """

    molecule_ids: collections.Counter
    unmapped: collections.Counter = dataclasses.field(
        default_factory=collections.Counter
    )

    def note(self, item: str) -> None:
        """Records one item that was not exported."""
        self.unmapped[item] += 1

    def note_fields(
        self, message: ord_schema.Message, path: str, exported: Iterable[str]
    ) -> None:
        """Records each set field of ``message`` that is not in ``exported``."""
        allowed = set(exported)
        for field, _ in message.ListFields():
            if field.name not in allowed:
                self.note(f"{path}.{field.name}" if path else field.name)

    def next_molecule_id(self) -> str:
        """Returns a molecule id not used before in this document."""
        self.molecule_ids["molecule"] += 1
        return f"m{self.molecule_ids['molecule']}"


def _units_attribute(
    message: ord_schema.UnitMessage, state: _ExportState, path: str
) -> str | None:
    """Returns the CML units QName for a unit message, or None if CML has none."""
    table = _EXPORT_UNITS.get(type(message), {})
    unit = table.get(message.units)
    if unit is None:
        state.note(f"{path} (units not set)")
    return unit


def _amount_element(
    parent: ET.Element, message: _AmountMessage, state: _ExportState, path: str
) -> None:
    """Writes a Mass, Moles, or Volume as a CML ``amount``."""
    unit = _units_attribute(message, state, path)
    if unit is None:
        return
    ET.SubElement(parent, "amount", units=unit).text = _format_value(message.value)
    if message.HasField("precision"):
        state.note(f"{path}.precision")


def _write_amount(
    parent: ET.Element, amount: reaction_pb2.Amount, state: _ExportState, path: str
) -> None:
    """Writes a mass, moles, or volume as a CML ``amount``.

    Any other kind is noted, except the unmeasured placeholder import writes.
    """
    kind = amount.WhichOneof("kind")
    if kind in ("mass", "moles", "volume"):
        _amount_element(parent, getattr(amount, kind), state, f"{path}.{kind}")
    elif kind == "unmeasured":
        if amount.unmeasured.details != NO_AMOUNT_DETAILS:
            state.note(f"{path}.unmeasured")
    if amount.HasField("volume_includes_solutes"):
        state.note(f"{path}.volume_includes_solutes")


def _structure_arrays(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
) -> list[ET.Element]:
    """Returns atomArray and bondArray elements for a compound's structure.

    Written by RDKit, so readers that take structure from atoms rather than from
    identifier strings (CDK, Open Babel, Marvin) see the molecule.

    Args:
        compound: The compound.

    Returns:
        The array elements without namespaces, or [] if no structure reads.
    """
    try:
        mol = message_helpers.mol_from_compound(compound)
    except ValueError:
        return []
    assert isinstance(mol, Chem.Mol)  # Without return_identifier the result is a Mol.
    try:
        block = Chem.MolToCMLBlock(mol)
    except (RuntimeError, ValueError):
        return []
    molecule = ET.fromstring(block).find(f"{{{CML_NAMESPACE}}}molecule")  # noqa: S314  (parses RDKit's own output)
    if molecule is None:
        return []
    arrays = []
    for child in molecule:
        if _local_name(child.tag) in ("atomArray", "bondArray"):
            for element in child.iter():
                element.tag = _local_name(element.tag)
            arrays.append(child)
    return arrays


def _identifier_element(
    parent: ET.Element,
    identifier: reaction_pb2.CompoundIdentifier | reaction_pb2.ReactionIdentifier,
    convention: str,
    *,
    is_custom: bool,
) -> None:
    """Writes a compound or reaction identifier as a CML ``identifier``.

    A CUSTOM identifier's details become its convention, which import reads back as
    CUSTOM details since it recognizes no such convention. Types written as
    "ord:<type>" keep their details in ``title``, which import reads for those only.

    Args:
        parent: The element to add the identifier to.
        identifier: The identifier.
        convention: The convention for its type.
        is_custom: Whether the identifier's type is CUSTOM.
    """
    if is_custom and identifier.details:
        convention = identifier.details
    element = ET.SubElement(parent, "identifier", convention=convention)
    if "\n" in identifier.value:
        element.text = identifier.value
    else:
        element.set("value", identifier.value)
    if identifier.details and not is_custom and convention.startswith("ord:"):
        element.set("title", identifier.details)


def _molecule_element(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    state: _ExportState,
    path: str,
) -> ET.Element:
    """Writes a compound's identifiers and structure as a CML ``molecule``."""
    molecule = ET.Element("molecule", id=state.next_molecule_id())
    for identifier in compound.identifiers:
        state.note_fields(
            identifier, f"{path}.identifiers", ("type", "value", "details")
        )
        if identifier.type == _CompoundIdentifier.NAME:
            ET.SubElement(molecule, "name").text = identifier.value
        elif identifier.type == _CompoundIdentifier.IUPAC_NAME:
            ET.SubElement(
                molecule, "name", convention="iupac:name"
            ).text = identifier.value
        else:
            name = _CompoundIdentifier.CompoundIdentifierType.Name(identifier.type)
            _identifier_element(
                molecule,
                identifier,
                _COMPOUND_CONVENTIONS.get(identifier.type, f"ord:{name.lower()}"),
                is_custom=identifier.type == _CompoundIdentifier.CUSTOM,
            )
        if identifier.details and identifier.type in _COMPOUND_TYPES_WITHOUT_DETAILS:
            state.note(f"{path}.identifiers.details")
    molecule.extend(_structure_arrays(compound))
    return molecule


def _write_texture(
    element: ET.Element, texture: reaction_pb2.Texture, state: _ExportState, path: str
) -> None:
    """Writes a texture as a CML ``state`` where stateType has a matching value."""
    for state_name, texture_type in _STATE_TEXTURES.items():
        if texture.type == texture_type and not texture.details:
            element.set("state", state_name)
            return
    if texture.type == _Texture.CUSTOM and texture.details in _CML_STATES:
        element.set("state", texture.details)
        return
    state.note(f"{path}.texture")


def _participant_element(
    tag: str,
    compound: reaction_pb2.Compound,
    state: _ExportState,
    path: str,
    title: str = "",
) -> ET.Element:
    """Writes an input Compound as a CML reactant or substance."""
    element = ET.Element(tag)
    if title:
        element.set("title", title)
    if compound.reaction_role != reaction_pb2.ReactionRole.UNSPECIFIED:
        element.set("role", _ReactionRole.Name(compound.reaction_role).lower())
    if compound.HasField("texture"):
        _write_texture(element, compound.texture, state, path)
    element.append(_molecule_element(compound, state, path))
    _write_amount(element, compound.amount, state, f"{path}.amount")
    state.note_fields(
        compound, path, ("identifiers", "amount", "reaction_role", "texture")
    )
    return element


def _write_inputs(
    reaction: reaction_pb2.Reaction,
    reactant_list: ET.Element,
    substance_list: ET.Element,
    state: _ExportState,
) -> None:
    """Writes every ReactionInput into the reactantList and substanceList.

    Reactants go to the reactantList and everything else to the substanceList. An
    input of several components with no reactant among them (a catalyst solution,
    say) becomes a nested substanceList; an input holding a reactant is split, since
    CML readers look for reactants in the reactantList, and its grouping is noted.

    Args:
        reaction: The Reaction being written.
        reactant_list: The reaction's ``reactantList``.
        substance_list: The reaction's ``substanceList``.
        state: The export state.
    """
    # Map iteration order is unspecified, so the key breaks addition_order ties.
    for key in sorted(
        reaction.inputs, key=lambda name: (reaction.inputs[name].addition_order, name)
    ):
        reaction_input = reaction.inputs[key]
        state.note_fields(reaction_input, "inputs", ("components",))
        components = list(reaction_input.components)
        path = "inputs.components"
        has_reactant = any(
            component.reaction_role == reaction_pb2.ReactionRole.REACTANT
            for component in components
        )
        if len(components) > 1 and not has_reactant:
            is_solution = any(
                component.reaction_role == reaction_pb2.ReactionRole.SOLVENT
                for component in components
            )
            mixture = ET.SubElement(
                substance_list,
                "substanceList",
                title=key,
                type="solution" if is_solution else "mixture",
            )
            for component in components:
                mixture.append(
                    _participant_element("substance", component, state, path)
                )
            continue
        if len(components) > 1:
            count = len(components)
            state.note(f"inputs[{key!r}] grouping ({count} components written apart)")
        title = key if len(components) == 1 else ""
        for component in components:
            is_reactant = component.reaction_role == reaction_pb2.ReactionRole.REACTANT
            parent = reactant_list if is_reactant else substance_list
            parent.append(
                _participant_element(
                    "reactant" if is_reactant else "substance",
                    component,
                    state,
                    path,
                    title,
                )
            )


def _write_product(
    product: reaction_pb2.ProductCompound, state: _ExportState
) -> ET.Element:
    """Writes a ProductCompound as a CML ``product``."""
    path = "outcomes.products"
    element = ET.Element("product")
    if product.reaction_role != reaction_pb2.ReactionRole.UNSPECIFIED:
        element.set("role", _ReactionRole.Name(product.reaction_role).lower())
    if product.HasField("texture"):
        _write_texture(element, product.texture, state, path)
    element.append(_molecule_element(product, state, path))
    for measurement in product.measurements:
        measurement_path = f"{path}.measurements"
        if (
            measurement.type == reaction_pb2.ProductMeasurement.YIELD
            and measurement.HasField("percentage")
        ):
            ET.SubElement(element, "amount", units="unit:percent").text = _format_value(
                measurement.percentage.value
            )
            if measurement.percentage.HasField("precision"):
                state.note(f"{measurement_path}.percentage.precision")
            state.note_fields(measurement, measurement_path, ("type", "percentage"))
        elif measurement.type == reaction_pb2.ProductMeasurement.AMOUNT and (
            measurement.amount.WhichOneof("kind") in ("mass", "moles", "volume")
        ):
            _write_amount(
                element, measurement.amount, state, f"{measurement_path}.amount"
            )
            state.note_fields(measurement, measurement_path, ("type", "amount"))
        else:
            name = reaction_pb2.ProductMeasurement.ProductMeasurementType.Name(
                measurement.type
            )
            state.note(f"{measurement_path} ({name})")
    state.note_fields(
        product, path, ("identifiers", "measurements", "reaction_role", "texture")
    )
    return element


def _scalar(
    parent: ET.Element,
    key: str,
    message: ord_schema.UnitMessage,
    state: _ExportState,
    path: str,
) -> None:
    """Writes a unit message as a conditionList ``scalar``."""
    unit = _units_attribute(message, state, path)
    if unit is None:
        return
    scalar = ET.SubElement(parent, "scalar", dictRef=f"cmlDict:{key}", units=unit)
    scalar.text = _format_value(message.value)
    if message.HasField("precision"):
        scalar.set("errorValue", _format_value(message.precision))


def _write_conditions(
    reaction: reaction_pb2.Reaction, condition_list: ET.Element, state: _ExportState
) -> None:
    """Writes temperature, pressure, pH, reaction time, and details as conditions."""
    conditions = reaction.conditions
    if conditions.temperature.HasField("setpoint"):
        _scalar(
            condition_list,
            "temperature",
            conditions.temperature.setpoint,
            state,
            "conditions.temperature.setpoint",
        )
    state.note_fields(conditions.temperature, "conditions.temperature", ("setpoint",))
    if conditions.pressure.HasField("setpoint"):
        _scalar(
            condition_list,
            "pressure",
            conditions.pressure.setpoint,
            state,
            "conditions.pressure.setpoint",
        )
    state.note_fields(conditions.pressure, "conditions.pressure", ("setpoint",))
    if conditions.HasField("ph"):
        ET.SubElement(
            condition_list, "scalar", dictRef="cmlDict:ph"
        ).text = _format_value(conditions.ph)
    if reaction.outcomes and reaction.outcomes[0].HasField("reaction_time"):
        _scalar(
            condition_list,
            "time",
            reaction.outcomes[0].reaction_time,
            state,
            "outcomes.reaction_time",
        )
    if conditions.details:
        ET.SubElement(condition_list, "description").text = conditions.details
    state.note_fields(
        conditions, "conditions", ("temperature", "pressure", "ph", "details")
    )


def _reaction_element(
    reaction: reaction_pb2.Reaction, molecule_ids: collections.Counter
) -> tuple[ET.Element, collections.Counter]:
    """Converts one ORD Reaction to a CML ``reaction`` element.

    Args:
        reaction: The Reaction.
        molecule_ids: Counter shared across the document for unique molecule ids.

    Returns:
        Tuple of the element and the counts of what was not exported.
    """
    state = _ExportState(molecule_ids=molecule_ids)
    element = ET.Element("reaction")
    if reaction.reaction_id:
        element.set("id", reaction.reaction_id)
    for identifier in reaction.identifiers:
        state.note_fields(identifier, "identifiers", ("type", "value", "details"))
        if identifier.type == _ReactionIdentifier.REACTION_TYPE:
            ET.SubElement(element, "name").text = identifier.value
        else:
            name = _ReactionIdentifier.ReactionIdentifierType.Name(identifier.type)
            _identifier_element(
                element,
                identifier,
                _REACTION_CONVENTIONS.get(identifier.type, f"ord:{name.lower()}"),
                is_custom=identifier.type == _ReactionIdentifier.CUSTOM,
            )
        if identifier.details and identifier.type in _REACTION_TYPES_WITHOUT_DETAILS:
            state.note("identifiers.details")
    reactant_list = ET.Element("reactantList")
    substance_list = ET.Element("substanceList")
    _write_inputs(reaction, reactant_list, substance_list, state)
    condition_list = ET.Element("conditionList")
    _write_conditions(reaction, condition_list, state)
    product_list = ET.Element("productList")
    if reaction.outcomes:
        outcome = reaction.outcomes[0]
        for product in outcome.products:
            product_list.append(_write_product(product, state))
        state.note_fields(outcome, "outcomes", ("products", "reaction_time"))
        if len(reaction.outcomes) > 1:
            state.note(f"outcomes[1:] ({len(reaction.outcomes) - 1} later outcomes)")
    for child in (reactant_list, substance_list, condition_list, product_list):
        if len(child):
            element.append(child)
    if reaction.notes.procedure_details:
        ET.SubElement(element, "description").text = reaction.notes.procedure_details
    state.note_fields(reaction.notes, "notes", ("procedure_details",))
    state.note_fields(
        reaction,
        "",
        ("identifiers", "inputs", "conditions", "outcomes", "notes", "reaction_id"),
    )
    return element, state.unmapped


def reactions_to_cml(
    reactions: Iterable[reaction_pb2.Reaction],
    *,
    title: str = "",
    description: str = "",
) -> str:
    """Writes Reactions as a CML ``reactionList`` document.

    Args:
        reactions: The Reactions to write.
        title: Title for the reactionList.
        description: Text for a ``description`` child of the reactionList.

    Returns:
        The document, with an XML declaration.
    """
    root = ET.Element("reactionList", _EXPORT_NAMESPACES)
    if title:
        root.set("title", title)
    if description:
        ET.SubElement(root, "description").text = description
    molecule_ids: collections.Counter = collections.Counter()
    for index, reaction in enumerate(reactions):
        element, unmapped = _reaction_element(reaction, molecule_ids)
        label = f"ORD reaction {index}"
        if reaction.reaction_id:
            label += f" ({reaction.reaction_id})"
        _log_unmapped(label, unmapped, "not exported")
        root.append(element)
    ET.indent(root)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        + ET.tostring(root, encoding="unicode")
        + "\n"
    )


def dataset_to_cml(dataset: dataset_pb2.Dataset) -> str:
    """Writes a Dataset as a CML ``reactionList`` document.

    Args:
        dataset: The Dataset.

    Returns:
        The document; the reactionList carries the dataset's name and description.
    """
    for field, _ in dataset.ListFields():
        if field.name not in ("name", "description", "reactions"):
            logger.warning("Dataset %s is not exported to CML.", field.name)
    return reactions_to_cml(
        dataset.reactions, title=dataset.name, description=dataset.description
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert CMLReact files to ORD Datasets and back."
    )
    commands = parser.add_subparsers(dest="command", required=True)
    to_ord = commands.add_parser("import", help="Read a CML file into an ORD Dataset.")
    to_ord.add_argument("--input", required=True, help="Path to the CML file.")
    to_ord.add_argument(
        "--output",
        required=True,
        help="Output path for the Dataset; the suffix picks the format "
        "(.pbtxt, .pb, .pb.gz, .parquet, ...).",
    )
    to_ord.add_argument(
        "--name", default="", help="Dataset name; defaults to the reactionList title."
    )
    to_ord.add_argument(
        "--description",
        default="",
        help="Dataset description; defaults to the reactionList description.",
    )
    to_ord.add_argument(
        "--username", default="", help="Depositor username for record_created.person."
    )
    to_ord.add_argument(
        "--person-name",
        default="",
        help="Depositor display name for record_created.person. Distinct from --name.",
    )
    to_ord.add_argument(
        "--orcid", default="", help="Depositor ORCID iD for record_created.person."
    )
    to_ord.add_argument(
        "--email",
        default="",
        help="Depositor email for record_created.person; ORD requires one.",
    )
    to_ord.add_argument(
        "--created-date",
        default="",
        help="record_created.time (e.g. 2024-01-15); ORD requires one.",
    )
    to_ord.add_argument(
        "--no-validate",
        action="store_true",
        help="Skip ORD validation, to write skeleton reactions that lack required "
        "detail.",
    )
    from_ord = commands.add_parser("export", help="Write an ORD Dataset as CML.")
    from_ord.add_argument("--input", required=True, help="Path to the ORD Dataset.")
    from_ord.add_argument(
        "--output", required=True, help="Output path for the CML file."
    )
    return parser.parse_args(argv)


def _import(args: argparse.Namespace) -> None:
    """Runs the import subcommand."""
    dataset = cml_to_dataset(
        pathlib.Path(args.input),
        name=args.name,
        description=args.description,
        username=args.username,
        person_name=args.person_name,
        orcid=args.orcid,
        email=args.email,
        created_date=args.created_date,
    )
    if not args.no_validate:
        try:
            validations.validate_datasets({"_COMBINED": dataset})
        except validations.ValidationError as error:
            logger.error(  # noqa: TRY400 — traceback is noise for user-facing validation errors
                "Validation failed (use --no-validate to write anyway):\n%s", error
            )
            sys.exit(1)
    datasets.save_dataset(dataset, args.output)
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), args.output)


def _export(args: argparse.Namespace) -> None:
    """Runs the export subcommand."""
    dataset = datasets.load_dataset(args.input, as_dataset=True)
    document = dataset_to_cml(dataset)
    with atomic_io.atomic_path(args.output) as temp_path:
        pathlib.Path(temp_path).write_text(document, encoding="utf-8")
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), args.output)


def main(args: argparse.Namespace) -> None:
    """Entry point for the CML converter."""
    if args.command == "import":
        _import(args)
    else:
        _export(args)


if __name__ == "__main__":
    main(parse_args())

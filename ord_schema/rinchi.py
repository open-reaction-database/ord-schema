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

"""Computes RInChI, the IUPAC Reaction InChI, and its keys from component InChIs.

RInChI 1.00 identifies a reaction by the standard InChIs of its reactants, products,
and agents (reagents, solvents, and catalysts, which it does not tell apart). This
module follows the RInChI 1.00 technical manual (InChI Trust, 2017):

* The RInChI sorts each group's InChIs, puts the reactant and product groups in
  alphabetical order of their joined InChIs (reversing the direction when they swap),
  and ends with the direction and a count of each group's no-structures.
* The Long-RInChIKey lists every component's InChIKey in RInChI order.
* The Short-RInChIKey hashes each group's major and minor InChI layers to a fixed
  length, with each group's net protonation and no-structure count.
* The Web-RInChIKey hashes the distinct components, ignoring roles and direction.

A no-structure is a component known to take part but not drawn: an empty molfile, or a
lone ``A``, ``R``, ``X``, or ``*`` atom. Component InChIs come from the InChI library
bundled with RDKit, which reads each molfile of an RXN block itself. Hashes are SHA-256
in the base-26 letters of an InChIKey. RAuxInfo, which records drawing coordinates for
rebuilding the reaction, is not computed.
"""

import dataclasses
import hashlib
import itertools
import string
from collections.abc import Iterable, Sequence

from rdkit.Chem import inchi, rdinchi

RINCHI_PREFIX = "RInChI=1.00.1S/"
STANDARD_INCHI_PREFIX = "InChI=1S/"
# The InChIKey of the empty InChI, which keys use for each no-structure.
NO_STRUCTURE_INCHIKEY = "MOSFIJXAXDLOML-UHFFFAOYSA-N"
# The major layer an InChIKey hashes for the empty InChI.
_NO_STRUCTURE_MAJOR = "/"
_PSEUDO_ATOMS = frozenset({"A", "R", "X", "*"})

_DIRECTION_LETTERS = {"+": "F", "-": "B", "=": "E"}
# The key slots RInChI 1.00 reserves for reaction conditions hold the empty hash.
_RESERVED = "UHFF"

_LETTERS = string.ascii_uppercase
# InChIKey's base-26 alphabet: each triplet of letters encodes 14 bits, so it uses
# 2**14 of the 26**3 triplets, leaving out those that start with E and TAA through TTV.
_TRIPLETS = tuple(
    triplet
    for triplet in (
        "".join(letters) for letters in itertools.product(_LETTERS, repeat=3)
    )
    if not triplet.startswith("E") and not "TAA" <= triplet <= "TTV"
)
_HASH_LENGTH = 17
# InChI return codes that come with an InChI: success, and success with a warning.
_INCHI_OK = frozenset({0, 1})


@dataclasses.dataclass(frozen=True)
class RInChI:
    """A reaction's RInChI and RInChIKeys.

    Attributes:
        rinchi: The RInChI string, starting ``RInChI=1.00.1S/``.
        long_key: The Long-RInChIKey, which lists each component's InChIKey.
        short_key: The fixed-length Short-RInChIKey.
        web_key: The Web-RInChIKey, which ignores component roles and direction.
    """

    rinchi: str
    long_key: str
    short_key: str
    web_key: str


@dataclasses.dataclass(frozen=True)
class _Component:
    """A structured component: its InChI and the parts of it that keys hash."""

    inchi: str
    body: str
    major: str
    protons: int
    minor: str

    @classmethod
    def from_inchi(cls, value: str) -> "_Component":
        """Splits a standard InChI as InChIKey does: major, protonation, minor.

        The major layers run from the formula through the connections, hydrogens, and
        charge (``/c``, ``/h``, ``/q``); ``/p`` gives the net protons; the minor
        layers are the rest, without their leading slash.

        Args:
            value: A standard InChI, starting ``InChI=1S/``.

        Returns:
            The component.

        Raises:
            ValueError: If ``value`` is not a standard InChI or its ``/p`` layer is
                unreadable.
        """
        if (
            not value.startswith(STANDARD_INCHI_PREFIX)
            or value == STANDARD_INCHI_PREFIX
        ):
            raise ValueError(f"not a standard InChI: {value!r}")
        body = value.removeprefix(STANDARD_INCHI_PREFIX)
        major_end = len(body)
        proton_start = None
        position = body.find("/")
        while position != -1:
            layer = body[position + 1 : position + 2]
            if layer == "p":
                proton_start = position
            elif layer not in ("c", "h", "q"):
                major_end = position
                break
            position = body.find("/", position + 1)
        if proton_start is None:
            major, protons = body[:major_end], 0
        else:
            major = body[:proton_start]
            try:
                protons = int(body[proton_start + 2 : major_end])
            except ValueError as error:
                raise ValueError(f"unreadable /p layer in {value!r}") from error
        return cls(
            inchi=value,
            body=body,
            major=major,
            protons=protons,
            minor=body[major_end + 1 :],
        )


@dataclasses.dataclass(frozen=True)
class _Group:
    """One RInChI group: reactants, products, or agents."""

    components: list[_Component]
    no_structures: int

    @classmethod
    def from_inchis(cls, inchis: Iterable[str | None]) -> "_Group":
        """Builds a group from InChIs, ``None`` marking a no-structure."""
        values = list(inchis)
        components = sorted(
            (_Component.from_inchi(value) for value in values if value is not None),
            key=lambda component: component.body,
        )
        return cls(components=components, no_structures=values.count(None))

    @property
    def layer(self) -> str:
        """The group's RInChI layer: its sorted InChIs, without prefix, joined by !."""
        return "!".join(component.body for component in self.components)


def inchi_hash(text: str, length: int) -> str:
    """Hashes text as an InChIKey block does, keeping the first ``length`` letters.

    The letters encode SHA-256 bits from the first, least significant bit first: four
    triplets of 14 bits, a doublet of bits 56 to 64, and a triplet from bit 64. The
    first 14 letters are the first block of an InChIKey whose major layers are
    ``text``.

    Args:
        text: The text to hash.
        length: How many letters to keep, at most 17.

    Returns:
        The hash letters.

    Raises:
        ValueError: If ``length`` is over 17.
    """
    if length > _HASH_LENGTH:
        raise ValueError(f"hash length {length} is over {_HASH_LENGTH}")
    digest = int.from_bytes(hashlib.sha256(text.encode()).digest(), "little")
    letters = [_TRIPLETS[digest >> start & 0x3FFF] for start in (0, 14, 28, 42)]
    doublet = digest >> 56 & 0x1FF
    letters.append(_LETTERS[doublet // 26] + _LETTERS[doublet % 26])
    letters.append(_TRIPLETS[digest >> 64 & 0x3FFF])
    return "".join(letters)[:length]


def _proton_letter(protons: int) -> str:
    """Writes net protons as InChIKey's last letter: N for none, M for -1, O for +1.

    Each further proton moves one letter on, and a count past 12 either way is A.
    """
    if abs(protons) > 12:
        return "A"
    return chr(ord("N") + protons)


def _count_letter(count: int) -> str:
    """Writes a no-structure count as one letter: Z for none, A for one, B for two."""
    if count == 0:
        return "Z"
    if count >= len(_LETTERS):
        raise ValueError(f"too many no-structures in one group: {count}")
    return _LETTERS[count - 1]


def _minor_hash(minors: Sequence[str], length: int) -> str:
    """Hashes minor layers joined by !, or the empty string when every one is empty."""
    return inchi_hash("!".join(minors) if any(minors) else "", length)


def _inchikey(component: _Component) -> str:
    """Returns a component's standard InChIKey."""
    key = inchi.InchiToInchiKey(component.inchi)
    if not key:
        raise ValueError(f"no InChIKey for {component.inchi!r}")
    return key


def rinchi_from_inchis(
    reactants: Iterable[str | None],
    products: Iterable[str | None],
    agents: Iterable[str | None] = (),
    *,
    equilibrium: bool = False,
) -> RInChI:
    """Computes the RInChI and RInChIKeys of a reaction from its components' InChIs.

    Args:
        reactants: Standard InChIs of the reactants, ``None`` for a no-structure.
        products: Standard InChIs of the products, ``None`` for a no-structure.
        agents: Standard InChIs of the agents, ``None`` for a no-structure.
        equilibrium: Whether the reaction is an equilibrium (``/d=``) rather than a
            forward reaction.

    Returns:
        The RInChI and its keys.

    Raises:
        ValueError: If a value is not a standard InChI or has no InChIKey, or a group
            has more than 25 no-structures, which the Short-RInChIKey cannot count.
    """
    groups = [
        _Group.from_inchis(reactants),
        _Group.from_inchis(products),
        _Group.from_inchis(agents),
    ]
    direction = "=" if equilibrium else "+"
    if groups[1].layer < groups[0].layer:
        groups[0], groups[1] = groups[1], groups[0]
        direction = "=" if equilibrium else "-"
    letter = _DIRECTION_LETTERS[direction]

    layers = [group.layer for group in groups]
    while layers and not layers[-1]:
        layers.pop()
    rinchi = f"{RINCHI_PREFIX}{'<>'.join(layers)}/d{direction}"
    if any(group.no_structures for group in groups):
        rinchi += "/u" + "-".join(str(group.no_structures) for group in groups)

    key_groups = [
        "-".join(
            [_inchikey(component) for component in group.components]
            + [NO_STRUCTURE_INCHIKEY] * group.no_structures
        )
        for group in groups
    ]
    while key_groups and not key_groups[-1]:
        key_groups.pop()
    long_key = f"Long-RInChIKey=SA-{letter}{_RESERVED}"
    if key_groups:
        long_key += "-" + "--".join(key_groups)

    majors = [
        inchi_hash("!".join(component.major for component in group.components), 10)
        for group in groups
    ]
    minors = [
        _proton_letter(sum(component.protons for component in group.components))
        + _minor_hash([component.minor for component in group.components], 4)
        for group in groups
    ]
    counts = "".join(_count_letter(group.no_structures) for group in groups)
    short_key = (
        f"Short-RInChIKey=SA-{letter}{_RESERVED}-{'-'.join(majors)}-"
        f"{'-'.join(minors)}-{counts}"
    )

    distinct = {
        component.body: component for group in groups for component in group.components
    }
    ordered = [distinct[body] for body in sorted(distinct)]
    web_majors = [component.major for component in ordered]
    web_minors = [component.minor for component in ordered]
    if any(group.no_structures for group in groups):
        web_majors.insert(0, _NO_STRUCTURE_MAJOR)
        web_minors.insert(0, "")
    web_key = (
        f"Web-RInChIKey={inchi_hash('!'.join(web_majors), _HASH_LENGTH)}-"
        f"{_proton_letter(sum(component.protons for component in ordered))}"
        f"{_minor_hash(web_minors, 12)}SA"
    )
    return RInChI(
        rinchi=rinchi, long_key=long_key, short_key=short_key, web_key=web_key
    )


def inchi_from_molblock(molblock: str) -> str | None:
    """Computes the standard InChI of a V2000 molfile, or None for a no-structure.

    Args:
        molblock: A V2000 molfile, from its header line through ``M  END``.

    Returns:
        The standard InChI, or None when the molfile has no atoms or only a lone
        ``A``, ``R``, ``X``, or ``*`` atom.

    Raises:
        ValueError: If the molfile is not V2000, or InChI cannot read it, as with a
            pseudo-atom bonded to other atoms.
    """
    lines = molblock.splitlines()
    counts = lines[3] if len(lines) > 3 else ""
    if "V3000" in counts:
        raise ValueError("V3000 molfiles are not supported")
    try:
        num_atoms, num_bonds = int(counts[0:3]), int(counts[3:6])
    except ValueError as error:
        raise ValueError(f"unreadable molfile counts line: {counts!r}") from error
    if num_atoms == 0:
        return None
    if num_atoms == 1 and num_bonds == 0 and len(lines) > 4:
        if lines[4][31:34].strip() in _PSEUDO_ATOMS:
            return None
    value, status, message, log, _ = rdinchi.MolBlockToInchi(molblock, "")
    if status not in _INCHI_OK or not value:
        raise ValueError(f"InChI cannot read a molfile: {message or log}".strip())
    return value


def _read_count(counts: str, start: int) -> int:
    """Reads one three-column count from an RXN counts line, blank meaning zero."""
    field = counts[start : start + 3]
    if not field.strip():
        return 0
    try:
        count = int(field)
    except ValueError as error:
        raise ValueError(f"unreadable RXN counts line: {counts!r}") from error
    if count < 0:
        raise ValueError(f"negative count in RXN counts line: {counts!r}")
    return count


def rinchi_from_rxn_block(rxn_block: str, *, equilibrium: bool = False) -> RInChI:
    """Computes the RInChI and RInChIKeys of a V2000 RXN block.

    Agents are read from a third count on the counts line when there is one.

    Args:
        rxn_block: A V2000 RXN block, starting with its ``$RXN`` line.
        equilibrium: Whether the reaction is an equilibrium rather than a forward
            reaction; an RXN block cannot say.

    Returns:
        The RInChI and its keys.

    Raises:
        ValueError: If the block is not a V2000 RXN block, its counts line is
            unreadable, has a negative count, or does not match its molecule count, or
            InChI cannot read one of its molfiles.
    """
    lines = rxn_block.splitlines()
    if not lines or not lines[0].startswith("$RXN"):
        raise ValueError("not an RXN block: the first line must be $RXN")
    if "V3000" in lines[0]:
        raise ValueError("V3000 RXN blocks are not supported")
    if len(lines) < 5:
        raise ValueError("RXN block has no counts line")
    counts = lines[4]
    num_reactants, num_products, num_agents = (
        _read_count(counts, start) for start in (0, 3, 6)
    )
    molblocks: list[list[str]] = []
    for line in lines[5:]:
        if line.startswith("$MOL"):
            molblocks.append([])
        elif molblocks:
            molblocks[-1].append(line)
    expected = num_reactants + num_products + num_agents
    if len(molblocks) != expected:
        raise ValueError(
            f"RXN counts line gives {expected} molecule(s), but the block has "
            f"{len(molblocks)}"
        )
    inchis = [inchi_from_molblock("\n".join(block) + "\n") for block in molblocks]
    return rinchi_from_inchis(
        reactants=inchis[:num_reactants],
        products=inchis[num_reactants : num_reactants + num_products],
        agents=inchis[num_reactants + num_products :],
        equilibrium=equilibrium,
    )

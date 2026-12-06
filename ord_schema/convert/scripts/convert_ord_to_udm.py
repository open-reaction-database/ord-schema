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

r"""Converts an ORD Dataset to a UDM v6.0.0 XML file.

UDM (Unified Data Model) is a Pistoia Alliance format (MIT license); see
https://github.com/PistoiaAlliance/UDM for the schema. This is the reverse of
convert_udm_to_ord: each Reaction becomes one UDM REACTION with one VARIATION, written
in the element order and with the units the UDM 6.0.0 schema allows. Every field that
convert_udm_to_ord would not give back from the file is listed at the end, with the
number of reactions that held it.

Example usage::

    python -m ord_schema.convert.scripts.convert_ord_to_udm \
        --input dataset.pb.gz \
        --output dataset.xml
"""

import argparse
import collections
import dataclasses
import datetime
import math
import os
import pathlib
import re
import sys
import xml.etree.ElementTree as ET
from collections.abc import Iterable

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

import ord_schema
from ord_schema import atomic_io, datasets, message_helpers
from ord_schema.logging import get_logger
from ord_schema.proto import dataset_pb2, reaction_pb2

logger = get_logger(__name__)

_Identifier = reaction_pb2.CompoundIdentifier
_ReactionIdentifier = reaction_pb2.ReactionIdentifier
_ReactionRole = reaction_pb2.ReactionRole
_Atmosphere = reaction_pb2.PressureConditions.Atmosphere
_Environment = reaction_pb2.ReactionSetup.ReactionEnvironment

# What convert_udm_to_ord writes for an input component with no amount, and on the
# MOLBLOCK identifiers it reads from MOLSTRUCTURE.
_NO_AMOUNT_DETAILS = "amount not reported in UDM"
_MOLBLOCK_DETAILS = "MOLECULE -> MOLSTRUCTURE from UDM"

# convert_udm_to_ord reads a LEGAL/DOI back as a dataset description of this form.
_DESCRIPTION_PREFIX = "UDM dataset DOI: "

# Spellings from the UDM 6.0.0 unit enumerations that ord_schema.units reads back as
# the same unit. UDM has no spelling for KPSI.
_UNITS: dict[type[ord_schema.Message], dict[int, str]] = {
    reaction_pb2.Mass: {
        reaction_pb2.Mass.KILOGRAM: "kg",
        reaction_pb2.Mass.GRAM: "g",
        reaction_pb2.Mass.MILLIGRAM: "mg",
        reaction_pb2.Mass.MICROGRAM: "ug",
    },
    reaction_pb2.Moles: {
        reaction_pb2.Moles.MOLE: "mol",
        reaction_pb2.Moles.MILLIMOLE: "mmol",
        reaction_pb2.Moles.MICROMOLE: "umol",
        reaction_pb2.Moles.NANOMOLE: "nmol",
    },
    reaction_pb2.Volume: {
        reaction_pb2.Volume.LITER: "L",
        reaction_pb2.Volume.MILLILITER: "mL",
        reaction_pb2.Volume.MICROLITER: "uL",
        reaction_pb2.Volume.NANOLITER: "nL",
    },
    reaction_pb2.Temperature: {
        reaction_pb2.Temperature.CELSIUS: "degC",
        reaction_pb2.Temperature.FAHRENHEIT: "degF",
        reaction_pb2.Temperature.KELVIN: "K",
    },
    reaction_pb2.Pressure: {
        reaction_pb2.Pressure.BAR: "bar",
        reaction_pb2.Pressure.ATMOSPHERE: "atm",
        reaction_pb2.Pressure.PSI: "psi",
        reaction_pb2.Pressure.PASCAL: "Pa",
        reaction_pb2.Pressure.KILOPASCAL: "KPa",
        reaction_pb2.Pressure.TORR: "torr",
        reaction_pb2.Pressure.MM_HG: "mmHg",
    },
    reaction_pb2.Time: {
        reaction_pb2.Time.DAY: "d",
        reaction_pb2.Time.HOUR: "hr",
        reaction_pb2.Time.MINUTE: "min",
        reaction_pb2.Time.SECOND: "s",
    },
}

# Role blocks, and the order of all VARIATION compound blocks in the UDM schema.
_ROLE_TAGS = {
    _ReactionRole.REACTANT: "REACTANT",
    _ReactionRole.REAGENT: "REAGENT",
    _ReactionRole.CATALYST: "CATALYST",
    _ReactionRole.SOLVENT: "SOLVENT",
}
_BLOCK_ORDER = ("REACTANT", "PRODUCT", "REAGENT", "CATALYST", "SOLVENT")

# The element for each kind of Amount. UDM gives only a REACTANT a SAMPLE_MASS.
_AMOUNT_TAGS = {"moles": "AMOUNT", "volume": "VOLUME", "mass": "SAMPLE_MASS"}

# ATMOSPHERE and PREPARATION text convert_udm_to_ord reads back as each type.
_ATMOSPHERES = {
    _Atmosphere.AIR: "air",
    _Atmosphere.NITROGEN: "nitrogen",
    _Atmosphere.ARGON: "argon",
    _Atmosphere.OXYGEN: "oxygen",
    _Atmosphere.HYDROGEN: "hydrogen",
    _Atmosphere.CARBON_MONOXIDE: "co",
    _Atmosphere.CARBON_DIOXIDE: "co2",
}
_ENVIRONMENTS = {
    _Environment.FUME_HOOD: "fume hood",
    _Environment.BENCH_TOP: "bench top",
    _Environment.GLOVE_BOX: "glove box",
    _Environment.GLOVE_BAG: "glove bag",
}
# Every PREPARATION text convert_udm_to_ord reads as an environment rather than as
# procedure, compared without case.
_ENVIRONMENT_KEYWORDS = frozenset(
    {
        "fume hood",
        "fume_hood",
        "bench",
        "bench top",
        "bench_top",
        "glove box",
        "glove_box",
        "glovebox",
        "glove bag",
        "glove_bag",
        "glovebag",
    }
)

# RXNSTRUCTURE formats, most preferred first, since UDM allows one per REACTION.
_RXNSTRUCTURE_FORMATS = ("rsmiles", "rxn", "rinchi", "cdxml")

# Patterns from the UDM 6.0.0 schema, Id-Ref and CAS-Id; the lexical form of
# xs:date, whose time zone runs from -14:00 to +14:00; and the date that starts a
# timestamp.
_ID_REF = re.compile(r"[0-9A-Za-z|+/=\-]{1,40}")
_CAS_NUMBER = re.compile(r"[0-9]{2,7}-[0-9][0-9]-[0-9]")
_XS_DATE = re.compile(
    r"[0-9]{4}-[0-9]{2}-[0-9]{2}(?:Z|[+-](?:(?:0[0-9]|1[0-3]):[0-5][0-9]|14:00))?"
)
_LEADING_DATE = re.compile(r"([0-9]{4}-[0-9]{2}-[0-9]{2})[T ]")

# Characters XML 1.0 cannot hold.
_XML_ILLEGAL = re.compile("[^\t\n\r\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]")

# convert_udm_to_ord puts every component into one input under this key.
_INPUT_KEY = "combined"
# Report entry for a reaction whose inputs import does not give back as grouped and
# named.
INPUT_GROUPING = "inputs (grouping)"


@dataclasses.dataclass(frozen=True)
class UdmDocument:
    """A UDM document and the fields convert_udm_to_ord would not read back from it.

    Attributes:
        xml: The document, with an XML declaration.
        dropped: Number of reactions that held each field path the document does not
            read back as, such as ``setup.vessel.type``: fields UDM has no element
            for, and fields whose element reads back as something else or not at
            all. Repeated fields and map entries are named without an index or key.
            ``INPUT_GROUPING`` counts reactions whose inputs are not one input
            keyed ``combined``, the one input import puts every component in.
    """

    xml: str
    dropped: collections.Counter[str]


@dataclasses.dataclass
class _Document:
    """State shared by every reaction in a document.

    Attributes:
        producer: LEGAL/PRODUCER, or empty when it is not written.
        legal_doi: LEGAL/DOI, or empty when it is not written.
        molecules: MOLECULE elements, in the order first referenced.
        citations: CITATION elements, in the order first referenced.
    """

    producer: str
    legal_doi: str
    molecules: list[ET.Element] = dataclasses.field(default_factory=list)
    citations: list[ET.Element] = dataclasses.field(default_factory=list)
    _molecule_ids: dict[tuple[str, str, str], str] = dataclasses.field(
        default_factory=dict
    )
    _citation_ids: dict[tuple[str, str], str] = dataclasses.field(default_factory=dict)
    _reaction_ids: set[str] = dataclasses.field(default_factory=set)

    def molecule_id(self, name: str, cas: str, molblock: str) -> str:
        """Returns the ID of a MOLECULE, adding it the first time it is seen.

        Args:
            name: Text of its NAME, or empty for none.
            cas: Text of its CAS, or empty for none.
            molblock: Text of its MOLSTRUCTURE, or empty for none.

        Returns:
            The molecule's ID.
        """
        key = (name, cas, molblock)
        if key not in self._molecule_ids:
            molecule_id = f"m{len(self._molecule_ids) + 1}"
            self._molecule_ids[key] = molecule_id
            element = ET.Element("MOLECULE", ID=molecule_id)
            if molblock:
                ET.SubElement(element, "MOLSTRUCTURE", format="molfile").text = molblock
            if name:
                ET.SubElement(element, "NAME").text = name
            if cas:
                ET.SubElement(element, "CAS").text = cas
            self.molecules.append(element)
        return self._molecule_ids[key]

    def citation_id(self, tag: str, text: str) -> str:
        """Returns the ID of a CITATION holding one DOI or PATENT_NUMBER.

        Args:
            tag: ``DOI`` or ``PATENT_NUMBER``.
            text: The element's text.

        Returns:
            The citation's ID.
        """
        key = (tag, text)
        if key not in self._citation_ids:
            citation_id = f"c{len(self._citation_ids) + 1}"
            self._citation_ids[key] = citation_id
            element = ET.Element("CITATION", ID=citation_id)
            ET.SubElement(element, tag).text = text
            self.citations.append(element)
        return self._citation_ids[key]

    def reaction_id(self, reaction_id: str) -> str:
        """Returns a REACTION ID: ``reaction_id`` when UDM allows it, else a new one.

        Args:
            reaction_id: The reaction's ``reaction_id``.

        Returns:
            An ID that matches the UDM Id-Ref pattern and is not used before in the
            document.
        """
        if not _ID_REF.fullmatch(reaction_id) or reaction_id in self._reaction_ids:
            number = len(self._reaction_ids) + 1
            while f"reaction-{number}" in self._reaction_ids:
                number += 1
            reaction_id = f"reaction-{number}"
        self._reaction_ids.add(reaction_id)
        return reaction_id


def write_udm(
    dataset: dataset_pb2.Dataset, filename: str | os.PathLike[str]
) -> collections.Counter[str]:
    """Writes a Dataset as a UDM XML file.

    Args:
        dataset: Dataset to write.
        filename: Output path.

    Returns:
        The number of reactions that held each field path the file does not read
        back as; see :class:`UdmDocument`.

    Raises:
        ValueError: If there are no reactions, or no compound UDM can hold; the UDM
            schema requires at least one REACTION and one MOLECULE.
    """
    document = dataset_to_udm(dataset)
    # A failed write leaves any earlier file at ``filename`` as it was.
    with atomic_io.atomic_path(filename) as temp_path:
        pathlib.Path(temp_path).write_text(document.xml, encoding="utf-8")
    return document.dropped


def dataset_to_udm(dataset: dataset_pb2.Dataset) -> UdmDocument:
    """Converts a Dataset into a UDM document.

    The dataset's name becomes LEGAL/TITLE. A description of the form
    convert_udm_to_ord writes, ``UDM dataset DOI: <DOI>``, becomes LEGAL/DOI when
    every reaction has a DOI, since import gives that DOI to any reaction without
    one. A warning names the other dataset fields that were set.

    Args:
        dataset: Dataset to convert.

    Returns:
        The document, with the reaction fields it could not hold counted in
        ``dropped``.

    Raises:
        ValueError: If there are no reactions, or no compound UDM can hold; the UDM
            schema requires at least one REACTION and one MOLECULE.
    """
    legal_doi = _legal_doi(dataset)
    title = _text(dataset.name) or ""
    unrestored = [
        field.name
        for field, _ in dataset.ListFields()
        if not (
            field.name == "reactions"
            or (field.name == "name" and title == dataset.name)
            or (field.name == "description" and legal_doi)
        )
    ]
    if unrestored:
        logger.warning(
            "Reading the UDM file back does not restore these Dataset fields: %s",
            ", ".join(unrestored),
        )
    return _udm_document(dataset.reactions, title=title, legal_doi=legal_doi)


def reactions_to_udm(
    reactions: Iterable[reaction_pb2.Reaction], *, title: str = ""
) -> UdmDocument:
    """Converts Reactions into a UDM document.

    Args:
        reactions: Reactions to convert.
        title: Text for LEGAL/TITLE, which import reads as the dataset name.

    Returns:
        The document, with the fields it could not hold counted in ``dropped``.

    Raises:
        ValueError: If there are no reactions, or no compound UDM can hold; the UDM
            schema requires at least one REACTION and one MOLECULE.
    """
    return _udm_document(reactions, title=_text(title) or "", legal_doi="")


def _udm_document(
    reactions: Iterable[reaction_pb2.Reaction], *, title: str, legal_doi: str
) -> UdmDocument:
    """Builds the document; see dataset_to_udm and reactions_to_udm.

    Args:
        reactions: Reactions to convert.
        title: Text for LEGAL/TITLE, or empty for none.
        legal_doi: Text for LEGAL/DOI, or empty for none.

    Returns:
        The document and its report.

    Raises:
        ValueError: If there are no reactions, or no compound UDM can hold; the UDM
            schema requires at least one REACTION and one MOLECULE.
    """
    reactions = list(reactions)
    if not reactions:
        raise ValueError("UDM requires at least one reaction")
    document = _Document(producer=_producer(reactions), legal_doi=legal_doi)
    reaction_elements = []
    dropped: collections.Counter[str] = collections.Counter()
    for reaction in reactions:
        remaining = reaction_pb2.Reaction()
        remaining.CopyFrom(reaction)
        reaction_elements.append(_reaction_element(remaining, document))
        dropped.update(set(message_helpers.set_field_paths(remaining)))
        if reaction.inputs and list(reaction.inputs) != [_INPUT_KEY]:
            dropped[INPUT_GROUPING] += 1
    if not document.molecules:
        raise ValueError(
            "UDM requires at least one MOLECULE, and no compound in these reactions has"
            " a structure, name, or CAS number UDM can hold"
        )
    timestamp = datetime.datetime.now(tz=datetime.UTC).replace(microsecond=0)
    root = ET.Element(
        "UDM", DATABASE="ORD", SEQUENCE="1", TIMESTAMP=timestamp.isoformat()
    )
    ET.SubElement(
        root, "UDM_VERSION", MAJOR="6", MINOR="0", REVISION="0", VERSIONTEXT="6.0.0"
    )
    legal = ET.Element("LEGAL")
    for tag, text in (
        ("PRODUCER", document.producer),
        ("TITLE", title),
        ("DOI", legal_doi),
    ):
        if text:
            ET.SubElement(legal, tag).text = text
    if len(legal):
        root.append(legal)
    if document.citations:
        ET.SubElement(root, "CITATIONS").extend(document.citations)
    ET.SubElement(root, "MOLECULES").extend(document.molecules)
    ET.SubElement(root, "REACTIONS").extend(reaction_elements)
    ET.indent(root)
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        + ET.tostring(root, encoding="unicode")
        + "\n"
    )
    return UdmDocument(xml=xml, dropped=dropped)


def _legal_doi(dataset: dataset_pb2.Dataset) -> str:
    """Returns the LEGAL/DOI that import reads back as the dataset's description.

    Args:
        dataset: The dataset.

    Returns:
        The DOI, or empty when the description is not of the form import writes or
        a reaction has no DOI that would keep import from giving it this one.
    """
    if not dataset.description.startswith(_DESCRIPTION_PREFIX):
        return ""
    doi = _text(dataset.description.removeprefix(_DESCRIPTION_PREFIX))
    if doi is None or dataset.description != f"{_DESCRIPTION_PREFIX}{doi}":
        return ""
    if not all(_text(reaction.provenance.doi) for reaction in dataset.reactions):
        return ""
    return doi


def _producer(reactions: list[reaction_pb2.Reaction]) -> str:
    """Returns the organization of every reaction's experimenter, if they share one.

    Import gives LEGAL/PRODUCER to the experimenter and the record creator of every
    reaction, so it is written only when the experimenters agree.

    Args:
        reactions: The reactions to write.

    Returns:
        The shared organization, or empty when there is none.
    """
    organizations = {
        _text(reaction.provenance.experimenter.organization) for reaction in reactions
    }
    if len(organizations) != 1:
        return ""
    return organizations.pop() or ""


def _reaction_element(
    reaction: reaction_pb2.Reaction, document: _Document
) -> ET.Element:
    """Builds a REACTION, clearing from ``reaction`` every field it reads back as.

    Args:
        reaction: Copy of the reaction to write. A field stays in it, for the report,
            when UDM has no element for it or its element would read back as
            something else or not at all.
        document: Shared document state.

    Returns:
        The REACTION element.
    """
    element = ET.Element("REACTION", ID=document.reaction_id(reaction.reaction_id))
    structure = _rxnstructure(reaction)
    if structure is not None:
        element.append(structure)
    variation = ET.SubElement(element, "VARIATION")
    provenance = reaction.provenance
    # Import fills the scientist into the record creator and into the person of the
    # one record_modified event a MODIFICATION_DATE makes.
    people = [provenance.record_created.person]
    created = _date_element("CREATION_DATE", provenance.record_created.time)
    if created is not None:
        variation.append(created)
    if provenance.record_modified:
        last_modified = provenance.record_modified[-1]
        modified = _date_element("MODIFICATION_DATE", last_modified.time)
        if modified is not None:
            variation.append(modified)
            people.append(last_modified.person)
    scientist = _scientist(provenance.experimenter, people)
    if scientist is not None:
        variation.append(scientist)
    blocks: dict[str, list[ET.Element]] = collections.defaultdict(list)
    _write_inputs(reaction, blocks, document)
    _write_products(reaction, blocks, document)
    for tag in _BLOCK_ORDER:
        variation.extend(blocks[tag])
    conditions = _conditions(reaction)
    if len(conditions):
        variation.append(conditions)
    for observation in reaction.observations:
        comment = _text(observation.comment)
        if comment is not None:
            ET.SubElement(variation, "COMMENT").text = comment
            _clear_if_restored(observation, "comment", comment)
    for citation_id in _citation_ids(provenance, document):
        ET.SubElement(variation, "CITATION", CIT_ID=citation_id)
    _clear_organizations(provenance, document.producer)
    if provenance.HasField("is_mined") and not provenance.is_mined:
        provenance.ClearField("is_mined")
    return element


def _newlines(text: str) -> str:
    """Returns text with CR and CRLF line breaks as LF, as an XML parser reads them."""
    return text.replace("\r\n", "\n").replace("\r", "\n")


def _text(value: str) -> str | None:
    """Returns text as convert_udm_to_ord reads it back, or None when none does.

    Import strips the text of every element but MOLSTRUCTURE and RXNSTRUCTURE.

    Args:
        value: Text to write.

    Returns:
        The text without surrounding whitespace, or None when it is empty or holds a
        character XML cannot.
    """
    text = _newlines(value).strip()
    if not text or _XML_ILLEGAL.search(text):
        return None
    return text


def _clear_if_restored(message: ord_schema.Message, field_name: str, text: str) -> None:
    """Clears a string field when import reads ``text`` back as its value.

    Args:
        message: Message holding the field.
        field_name: Name of the field.
        text: Text written for the field, as import reads it back.
    """
    if getattr(message, field_name) == text:
        message.ClearField(field_name)


def _number(value: float) -> str:
    """Formats a float32 value with the fewest digits that read back as it.

    The format is positional, since AMOUNT, SAMPLE_MASS, and the like are
    xs:decimal, which has no exponent.

    Args:
        value: A finite value of a float field.

    Returns:
        The text.
    """
    return np.format_float_positional(np.float32(value), trim="-")


def _rxnstructure_format(identifier: reaction_pb2.ReactionIdentifier) -> str | None:
    """Returns the RXNSTRUCTURE format for a reaction identifier, or None."""
    if identifier.type == _ReactionIdentifier.REACTION_SMILES:
        return "rsmiles"
    if identifier.type == _ReactionIdentifier.RINCHI:
        return "rinchi"
    if identifier.type == _ReactionIdentifier.CUSTOM and identifier.details in (
        "rxn",
        "cdxml",
    ):
        return identifier.details
    if identifier.type == _ReactionIdentifier.RDFILE and identifier.value.lstrip(
        "\r\n"
    ).startswith("$RXN"):
        return "rxn"
    return None


def _rxnstructure(reaction: reaction_pb2.Reaction) -> ET.Element | None:
    """Writes the one reaction identifier UDM can hold as RXNSTRUCTURE.

    Import reads the text as recorded, and reads the format back as the identifier
    type: ``rsmiles`` as REACTION_SMILES, ``rinchi`` as RINCHI, and ``rxn`` and
    ``cdxml`` as CUSTOM with the format as details. An RDFILE identifier holding an
    RXN block is written as ``rxn``, so its type is not restored.

    Args:
        reaction: The reaction; the identifier fields written are cleared.

    Returns:
        The element, or None when no identifier has a format UDM names.
    """
    best: tuple[int, reaction_pb2.ReactionIdentifier] | None = None
    for identifier in reaction.identifiers:
        udm_format = _rxnstructure_format(identifier)
        text = _newlines(identifier.value)
        if udm_format is None or not text.strip() or _XML_ILLEGAL.search(text):
            continue
        rank = _RXNSTRUCTURE_FORMATS.index(udm_format)
        if best is None or rank < best[0]:
            best = (rank, identifier)
    if best is None:
        return None
    rank, identifier = best
    text = _newlines(identifier.value)
    element = ET.Element("RXNSTRUCTURE", format=_RXNSTRUCTURE_FORMATS[rank])
    element.text = text
    if text == identifier.value:
        identifier.ClearField("value")
    if identifier.type == _ReactionIdentifier.CUSTOM:
        identifier.ClearField("details")
    if identifier.type != _ReactionIdentifier.RDFILE:
        identifier.ClearField("type")
    return element


def _date_element(tag: str, time: reaction_pb2.DateTime) -> ET.Element | None:
    """Writes a DateTime as an xs:date, clearing it when that is all it holds.

    A value with a time of day is written as its date, so it stays in the report.

    Args:
        tag: ``CREATION_DATE`` or ``MODIFICATION_DATE``.
        time: The DateTime.

    Returns:
        The element, or None when the value does not start with a calendar date.
    """
    text = _text(time.value)
    if text is None:
        return None
    if _XS_DATE.fullmatch(text):
        written = text
    else:
        match = _LEADING_DATE.match(text)
        if match is None:
            return None
        written = match.group(1)
    try:
        datetime.date.fromisoformat(written[:10])
    except ValueError:
        return None
    element = ET.Element(tag)
    element.text = written
    _clear_if_restored(time, "value", written)
    return element


def _scientist(
    experimenter: reaction_pb2.Person, people: list[reaction_pb2.Person]
) -> ET.Element | None:
    """Writes the experimenter as SCIENTIST.

    UDM requires the scientist's NAME. Import gives that name and email to the
    experimenter and to ``people``, so those are cleared where they match.

    Args:
        experimenter: The experimenter; the fields written are cleared.
        people: Other people import gives the scientist's name and email.

    Returns:
        The element, or None when the experimenter has no name.
    """
    name = _text(experimenter.name)
    if name is None:
        return None
    element = ET.Element("SCIENTIST")
    ET.SubElement(element, "NAME").text = name
    email = _text(experimenter.email)
    if email is not None:
        ET.SubElement(element, "EMAIL").text = email
    for person in (experimenter, *people):
        _clear_if_restored(person, "name", name)
        if email is not None:
            _clear_if_restored(person, "email", email)
    return element


def _clear_organizations(
    provenance: reaction_pb2.ReactionProvenance, producer: str
) -> None:
    """Clears the organizations import restores from LEGAL/PRODUCER."""
    if not producer:
        return
    for person in (provenance.experimenter, provenance.record_created.person):
        _clear_if_restored(person, "organization", producer)


def _citation_ids(
    provenance: reaction_pb2.ReactionProvenance, document: _Document
) -> list[str]:
    """Adds CITATIONs for the reaction's DOI and patent and returns their IDs.

    Import takes the first DOI and the first patent number of a variation's
    citations, normalizing the DOI, and falls back to LEGAL/DOI. A DOI that
    LEGAL/DOI already gives back needs no citation.

    Args:
        provenance: The reaction's provenance; the fields written are cleared.
        document: Shared document state.

    Returns:
        IDs of the citations the variation cites.
    """
    citation_ids = []
    doi = _text(provenance.doi)
    if doi is not None:
        legal_doi = _normalize_doi(document.legal_doi) if document.legal_doi else ""
        restored = _normalize_doi(doi)
        if restored != legal_doi:
            citation_ids.append(document.citation_id("DOI", doi))
        if restored == provenance.doi:
            provenance.ClearField("doi")
    patent = _text(provenance.patent)
    if patent is not None:
        citation_ids.append(document.citation_id("PATENT_NUMBER", patent))
        _clear_if_restored(provenance, "patent", patent)
    return citation_ids


def _normalize_doi(text: str) -> str:
    """Returns a DOI as convert_udm_to_ord records it."""
    try:
        return message_helpers.parse_doi(text)
    except ValueError:
        return text


def _write_inputs(
    reaction: reaction_pb2.Reaction,
    blocks: dict[str, list[ET.Element]],
    document: _Document,
) -> None:
    """Writes each input component with a UDM role as a role block.

    Import puts every component in one input, grouped by role, so the inputs are
    written in addition order and their grouping is not kept.

    Args:
        reaction: The reaction; the fields written are cleared.
        blocks: Role blocks by tag, to add to.
        document: Shared document state.
    """
    for key in sorted(
        reaction.inputs, key=lambda key: (reaction.inputs[key].addition_order, key)
    ):
        for component in reaction.inputs[key].components:
            tag = _ROLE_TAGS.get(component.reaction_role)
            if tag is None:
                continue
            molecule_id = _molecule_id(component, document)
            if molecule_id is None:
                continue
            block = ET.Element(tag)
            ET.SubElement(block, "MOLECULE", MOL_ID=molecule_id)
            _write_amount(block, component.amount, component.reaction_role)
            component.ClearField("reaction_role")
            blocks[tag].append(block)


def _write_products(
    reaction: reaction_pb2.Reaction,
    blocks: dict[str, list[ET.Element]],
    document: _Document,
) -> None:
    """Writes the first outcome's products, each with its first percentage yield.

    Import leaves a product's reaction_role unset, so the role is not cleared.

    Args:
        reaction: The reaction; the fields written are cleared.
        blocks: Role blocks by tag, to add to.
        document: Shared document state.
    """
    if not reaction.outcomes:
        return
    for product in reaction.outcomes[0].products:
        molecule_id = _molecule_id(product, document)
        if molecule_id is None:
            continue
        block = ET.Element("PRODUCT")
        ET.SubElement(block, "MOLECULE", MOL_ID=molecule_id)
        measurement = next(
            (
                measurement
                for measurement in product.measurements
                if measurement.type == reaction_pb2.ProductMeasurement.YIELD
                and measurement.percentage.HasField("value")
                and math.isfinite(measurement.percentage.value)
            ),
            None,
        )
        if measurement is not None:
            _write_value(block, "YIELD", measurement.percentage, unit=None)
            measurement.ClearField("type")
        blocks["PRODUCT"].append(block)


def _molecule_id(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    document: _Document,
) -> str | None:
    """Adds a compound's MOLECULE and returns its ID.

    Import gives a compound with a readable MOLSTRUCTURE one MOLBLOCK identifier, and
    a compound without one a NAME identifier: the MOLECULE's NAME, else its CAS
    number. The name and CAS number are written whenever the compound has them, for
    other readers, but they read back only when there is no structure.

    Args:
        compound: Input component or product; the identifier fields import
            restores are cleared.
        document: Shared document state.

    Returns:
        The molecule ID, or None when the compound has no structure, name, or CAS
        number UDM can hold; import would drop it.
    """
    molblock, structure = _structure(compound)
    name = _find_text(compound, _Identifier.NAME) or _find_text(
        compound, _Identifier.IUPAC_NAME
    )
    cas = _find_text(compound, _Identifier.CAS_NUMBER, pattern=_CAS_NUMBER)
    if not (molblock or name or cas):
        return None
    if structure is not None:
        if structure.value == molblock:
            structure.ClearField("value")
        if structure.details == _MOLBLOCK_DETAILS:
            structure.ClearField("details")
        structure.ClearField("type")
    elif not molblock:
        restored = name or cas
        assert restored is not None  # Checked above.
        identifier, text = restored
        _clear_if_restored(identifier, "value", text)
        # An IUPAC name or CAS number reads back as a NAME, so its type stays.
        if identifier.type == _Identifier.NAME:
            identifier.ClearField("type")
    return document.molecule_id(
        name[1] if name else "", cas[1] if cas else "", molblock
    )


def _find_text(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    identifier_type: int,
    *,
    pattern: re.Pattern[str] | None = None,
) -> tuple[reaction_pb2.CompoundIdentifier, str] | None:
    """Returns the first identifier of a type with text UDM can hold, and the text.

    Args:
        compound: The compound.
        identifier_type: CompoundIdentifier type to look for.
        pattern: Pattern the text must match in full, if any.

    Returns:
        The identifier and its text, or None when there is none.
    """
    for identifier in compound.identifiers:
        if identifier.type != identifier_type:
            continue
        text = _text(identifier.value)
        if text is not None and (pattern is None or pattern.fullmatch(text)):
            return identifier, text
    return None


def _structure(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
) -> tuple[str, reaction_pb2.CompoundIdentifier | None]:
    """Returns the MolBlock to write for a compound and the identifier it came from.

    A MOLBLOCK identifier RDKit can read is written as recorded, ending in one line
    feed, which is the form import reads back. Otherwise RDKit draws a MolBlock from
    the compound's best structural identifier, which reads back as a new MOLBLOCK
    identifier rather than as the one it came from.

    Args:
        compound: The compound.

    Returns:
        The MolBlock, or empty when the compound has no structure RDKit can read,
        and the MOLBLOCK identifier written as recorded, or None.
    """
    for identifier in compound.identifiers:
        if identifier.type != _Identifier.MOLBLOCK:
            continue
        molblock = _newlines(identifier.value).rstrip() + "\n"
        if not _XML_ILLEGAL.search(molblock) and _molblock_parses(molblock):
            return molblock, identifier
    try:
        mol = message_helpers.mol_from_compound(compound)
    except ValueError:
        return "", None
    assert isinstance(mol, Chem.Mol)  # Without return_identifier the result is a Mol.
    mol = Chem.Mol(mol)
    if not mol.GetNumConformers():
        rdDepictor.Compute2DCoords(mol)
    molblock = Chem.MolToMolBlock(mol)
    return (molblock, None) if _molblock_parses(molblock) else ("", None)


def _molblock_parses(molblock: str) -> bool:
    """Tests whether import records a MolBlock, using ORD's own parse check."""
    return message_helpers.identifier_parses_unsanitized(_Identifier.MOLBLOCK, molblock)


def _write_amount(block: ET.Element, amount: reaction_pb2.Amount, role: int) -> None:
    """Writes a mass, moles, or volume as the role block's amount.

    Precision has no place in a UDM amount. Import gives a component with no amount
    the placeholder ``_NO_AMOUNT_DETAILS``, so that placeholder is cleared.

    Args:
        block: The role block.
        amount: The component's amount; the fields written are cleared.
        role: The component's reaction role.
    """
    kind = amount.WhichOneof("kind")
    if kind == "unmeasured":
        unmeasured = amount.unmeasured
        if (
            unmeasured.type == reaction_pb2.UnmeasuredAmount.CUSTOM
            and unmeasured.details == _NO_AMOUNT_DETAILS
        ):
            unmeasured.ClearField("type")
            unmeasured.ClearField("details")
        return
    if kind not in _AMOUNT_TAGS or (kind == "mass" and role != _ReactionRole.REACTANT):
        return
    message = getattr(amount, kind)
    unit = _UNITS[type(message)].get(message.units)
    if (
        unit is None
        or not message.HasField("value")
        or not math.isfinite(message.value)
    ):
        return
    ET.SubElement(block, _AMOUNT_TAGS[kind], unit=unit).text = _number(message.value)
    message.ClearField("value")
    message.ClearField("units")


def _conditions(reaction: reaction_pb2.Reaction) -> ET.Element:
    """Writes the procedure and one CONDITION_GROUP, in UDM schema order.

    Args:
        reaction: The reaction; the fields written are cleared.

    Returns:
        The CONDITIONS element, empty when there is nothing to write.
    """
    conditions_element = ET.Element("CONDITIONS")
    notes = reaction.notes
    procedure = _text(notes.procedure_details)
    # Import reads an environment keyword as the environment, not as procedure.
    if procedure is not None and procedure.lower() not in _ENVIRONMENT_KEYWORDS:
        ET.SubElement(conditions_element, "PREPARATION").text = procedure
        _clear_if_restored(notes, "procedure_details", procedure)
    group = ET.Element("CONDITION_GROUP")
    conditions = reaction.conditions
    atmosphere = conditions.pressure.atmosphere
    if atmosphere.type in _ATMOSPHERES:
        ET.SubElement(group, "ATMOSPHERE").text = _ATMOSPHERES[atmosphere.type]
        atmosphere.ClearField("type")
    if conditions.HasField("ph") and math.isfinite(conditions.ph):
        ET.SubElement(ET.SubElement(group, "PH"), "exact").text = _number(conditions.ph)
        conditions.ClearField("ph")
    environment = reaction.setup.environment
    if environment.type in _ENVIRONMENTS:
        ET.SubElement(group, "PREPARATION").text = _ENVIRONMENTS[environment.type]
        environment.ClearField("type")
    if conditions.pressure.HasField("setpoint"):
        _write_measure(group, "PRESSURE", conditions.pressure.setpoint)
    if conditions.HasField("reflux"):
        ET.SubElement(group, "REFLUX").text = str(conditions.reflux).lower()
        conditions.ClearField("reflux")
    if conditions.temperature.HasField("setpoint"):
        _write_measure(group, "TEMPERATURE", conditions.temperature.setpoint)
    if reaction.outcomes and reaction.outcomes[0].HasField("reaction_time"):
        _write_measure(group, "TIME", reaction.outcomes[0].reaction_time)
    _write_stirring(group, conditions.stirring)
    # Import never sets conditions_are_dynamic to False, which is its default.
    if conditions.HasField("conditions_are_dynamic") and not (
        conditions.conditions_are_dynamic
    ):
        conditions.ClearField("conditions_are_dynamic")
    if len(group):
        conditions_element.append(group)
    return conditions_element


def _write_stirring(
    group: ET.Element, stirring: reaction_pb2.StirringConditions
) -> None:
    """Writes a stirring rate in rpm.

    Import reads it back as a CUSTOM method with details ``<rpm> rpm``, so the type
    and details are cleared only when they are those.

    Args:
        group: The CONDITION_GROUP.
        stirring: The stirring conditions; the fields written are cleared.
    """
    rpm = stirring.rate.rpm
    if rpm <= 0:
        return
    ET.SubElement(ET.SubElement(group, "STIRRING", unit="rpm"), "exact").text = str(rpm)
    stirring.rate.ClearField("rpm")
    if stirring.type == reaction_pb2.StirringConditions.CUSTOM:
        stirring.ClearField("type")
    if stirring.details == f"{rpm} rpm":
        stirring.ClearField("details")


def _write_measure(
    parent: ET.Element,
    tag: str,
    message: reaction_pb2.Temperature | reaction_pb2.Pressure | reaction_pb2.Time,
) -> None:
    """Writes a temperature, pressure, or time whose units UDM spells."""
    unit = _UNITS[type(message)].get(message.units)
    if unit is not None:
        _write_value(parent, tag, message, unit=unit)


def _write_value(
    parent: ET.Element,
    tag: str,
    message: ord_schema.UnitMessage | reaction_pb2.Percentage,
    *,
    unit: str | None,
) -> None:
    """Writes a value as ``exact``, or with its precision as ``min`` and ``max``.

    Import reads a range as its midpoint, with half its width as the precision. The
    precision is written as a range only when that reads back as the same value and
    precision; otherwise it stays in the report.

    Args:
        parent: Element to add to.
        tag: Tag of the element to add.
        message: Message with ``value`` and ``precision``; the fields written are
            cleared.
        unit: The ``unit`` attribute, or None for a percentage.
    """
    if not message.HasField("value") or not math.isfinite(message.value):
        return
    element = ET.SubElement(parent, tag)
    if unit is not None:
        element.set("unit", unit)
        message.ClearField("units")
    bounds = _range_bounds(message)
    if bounds is None:
        ET.SubElement(element, "exact").text = _number(message.value)
    else:
        ET.SubElement(element, "min").text = bounds[0]
        ET.SubElement(element, "max").text = bounds[1]
        message.ClearField("precision")
    message.ClearField("value")


def _range_bounds(
    message: ord_schema.UnitMessage | reaction_pb2.Percentage,
) -> tuple[str, str] | None:
    """Returns min and max text that import reads back as the value and precision.

    Args:
        message: Message with a finite ``value``.

    Returns:
        The bounds, or None when there is no positive precision or the bounds would
        not read back as the same float32 value and precision.
    """
    if not message.HasField("precision"):
        return None
    value, precision = np.float64(message.value), np.float64(message.precision)
    if not (math.isfinite(precision) and precision > 0):
        return None
    low, high = (
        np.format_float_positional(bound, trim="-")
        for bound in (value - precision, value + precision)
    )
    half_width = (float(high) - float(low)) / 2
    if np.float32(float(low) + half_width) != np.float32(value) or np.float32(
        half_width
    ) != np.float32(precision):
        return None
    return low, high


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert an ORD Dataset to a UDM v6.0.0 XML file."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to the ORD Dataset (*.pb, *.pb.gz, *.pbtxt, *.json, or *.parquet).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output path for the UDM XML file. Defaults to <input stem>.xml beside "
        "the input.",
    )
    return parser.parse_args(argv)


def _default_output(input_path: pathlib.Path) -> pathlib.Path:
    """Returns <input stem>.xml, removing a compression suffix first."""
    stem = input_path.name.removesuffix(".gz")
    return input_path.with_name(pathlib.Path(stem).stem + ".xml")


def main(args: argparse.Namespace) -> None:
    """Entry point for the ORD → UDM converter."""
    input_path = pathlib.Path(args.input)
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    dataset = datasets.load_dataset(input_path, as_dataset=True)
    output_path = (
        pathlib.Path(args.output) if args.output else _default_output(input_path)
    )
    dropped = write_udm(dataset, output_path)
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), output_path)
    if dropped:
        lines = "\n".join(
            f"  {path}: {count} of {len(dataset.reactions)} reaction(s)"
            for path, count in sorted(
                dropped.items(), key=lambda item: (-item[1], item[0])
            )
        )
        logger.warning(
            "Reading the UDM file back with convert_udm_to_ord does not restore "
            "these fields:\n%s",
            lines,
        )


if __name__ == "__main__":
    main(parse_args())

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

r"""Converts between ORD Datasets and MDL RXN files or RDfiles.

The direction follows ``--input``: an ORD Dataset (``.pb``, ``.pbtxt``, or ``.json``,
optionally gzipped, or ``.parquet``) is exported, and anything else is imported.

**Import** reads a single RXN block (V2000 or V3000) or an RDfile of reaction records,
telling them apart by content. Each reaction becomes a skeleton Reaction: reactants and
agents are components of one input, products are the products of one outcome, and the
reaction is recorded twice, as the RXN block itself (an ``RDFILE`` identifier) and as a
reaction SMILES or CXSMILES written from it, atom maps included. Agents get the
``REAGENT`` role, since an RXN block does not say which is a solvent or a catalyst. The
RXN name line and an RDfile registry number are kept as ``CUSTOM`` identifiers.

RDfile data fields with an obvious home are mapped there when the field name, after its
last ``:`` and without an index such as ``(1)``, is one of:

* ``DOI``: ``provenance.doi``.
* ``YIELD``: a percentage yield on the only product, read from ``85`` or ``85%``.
* ``TEMPERATURE``: the temperature setpoint, when it gives units (``25 C``).
* ``TIME``: the outcome's reaction time, when it gives units (``2 h``).

A field is mapped only when it is the record's only field with that name and its value
reads; everything else is kept as text in ``provenance.reaction_metadata`` under the
field name. Amounts and the rest of what ORD records are not in the format, so the
reactions validate only once provenance is added (``--email``, ``--created-date``, and
a depositor name) and are skeletons to fill in.

**Export** writes an RXN block per reaction, a single ``.rxn`` file for a dataset of one
reaction or an ``.rdf`` RDfile for any number, with the ``reaction_id`` on the RXN name
line. The structures come from the reaction SMILES that
:func:`convert_reaction_smiles.reaction_smiles_for_export` chooses, so a recorded one
wins, with its atom maps. Only structures and reaction roles are written: solvents and
catalysts are written as agents beside reagents, and amounts, conditions, workups,
measurements, provenance, notes, ``reaction_metadata``, drawing coordinates, and
components without a readable structure are lost. Agents go in a third count on the
V2000 counts line, an extension RDKit reads and other readers may not.

Example usage::

    python -m ord_schema.convert.scripts.convert_rxn \
        --input reactions.rdf --output dataset.pbtxt \
        --name "Amide couplings" --description "Imported from reactions.rdf" \
        --email me@example.com --created-date 2026-12-04

    python -m ord_schema.convert.scripts.convert_rxn \
        --input dataset.pb.gz --output reactions.rdf
"""

import argparse
import dataclasses
import datetime
import pathlib
import re
from collections import Counter
from collections.abc import Callable, Sequence
from typing import TypeVar

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ord_schema import atomic_io, message_helpers, units
from ord_schema.convert.scripts import convert_reaction_smiles
from ord_schema.logging import get_logger
from ord_schema.proto import reaction_pb2

logger = get_logger(__name__)

EXTRACTED_FROM_RXN = "Extracted from an RXN block"
NAME_DETAILS = "Name line of an RXN block"
REGISTRY_DETAILS = {
    "$RIREG": "RDfile internal registry number",
    "$REREG": "RDfile external registry number",
}

_UNIT_RESOLVER = units.UnitResolver()
UnitMessageT = TypeVar("UnitMessageT", reaction_pb2.Temperature, reaction_pb2.Time)
_PERCENTAGE_PATTERN = re.compile(r"(\d+(?:\.\d+)?)\s*%?")
_FIELD_INDEX_PATTERN = re.compile(r"\(\d+\)$")


# ---------------------------------------------------------------------------
# Import
# ---------------------------------------------------------------------------


def reaction_from_rxn_block(rxn_block: str) -> reaction_pb2.Reaction:
    """Builds a skeleton Reaction from an RXN block.

    Structures are sanitized and stripped of explicit hydrogens where RDKit can do so;
    a block it cannot sanitize is kept as drawn, with a warning, since ORD carries
    structures RDKit reads but will not sanitize.

    Args:
        rxn_block: A V2000 or V3000 RXN block, starting with its ``$RXN`` line.

    Returns:
        A Reaction holding the block's structures and roles, the block as an ``RDFILE``
        identifier, a reaction SMILES written from it with its atom maps, and the name
        line, if any, as a ``CUSTOM`` identifier.

    Raises:
        ValueError: If RDKit cannot read the block, or it holds no molecules.
    """
    try:
        rdkit_reaction = rdChemReactions.ReactionFromRxnBlock(rxn_block)
    except (ValueError, RuntimeError) as error:
        raise ValueError(f"cannot read RXN block: {error}") from error
    if not (
        rdkit_reaction.GetNumReactantTemplates()
        or rdkit_reaction.GetNumAgentTemplates()
        or rdkit_reaction.GetNumProductTemplates()
    ):
        raise ValueError("RXN block has no molecules")
    try:
        rdkit_reaction = rdChemReactions.ReactionFromRxnBlock(
            rxn_block, sanitize=True, removeHs=True
        )
    except (ValueError, RuntimeError) as error:
        logger.warning("Keeping RXN structures unsanitized: %s", error)
    message = convert_reaction_smiles.reaction_from_rdkit(
        rdkit_reaction, details=EXTRACTED_FROM_RXN, input_key="from_rxn_block"
    )
    message.identifiers.add(
        type=reaction_pb2.ReactionIdentifier.RDFILE, value=rxn_block
    )
    convert_reaction_smiles.add_reaction_smiles_identifier(
        message, convert_reaction_smiles.write_reaction_smiles(rdkit_reaction)
    )
    lines = rxn_block.splitlines()
    name = lines[1].strip() if len(lines) > 1 else ""
    if name:
        message.identifiers.add(
            type=reaction_pb2.ReactionIdentifier.CUSTOM,
            details=NAME_DETAILS,
            value=name,
        )
    return message


@dataclasses.dataclass
class RDfileRecord:
    """One reaction record of an RDfile.

    Attributes:
        line_number: Line of the record's ``$RFMT``, counted from 1.
        rxn_block: The record's RXN block, ending in a newline; empty if it has none.
        registry: ``($RIREG or $REREG, number)`` from the ``$RFMT`` line, if given.
        data: ``(field name, datum)`` pairs in file order. A datum spanning several
            lines keeps its line breaks.
    """

    line_number: int
    rxn_block: str = ""
    registry: tuple[str, str] | None = None
    data: list[tuple[str, str]] = dataclasses.field(default_factory=list)


def parse_rdfile(text: str) -> list[RDfileRecord]:
    """Splits an RDfile into its reaction records.

    A datum continues onto every following line that does not start a new field, datum,
    or record, so a multi-line datum and an embedded ``$DATUM $MFMT`` molfile are kept
    whole.

    Args:
        text: RDfile contents.

    Returns:
        The reaction records, in file order.

    Raises:
        ValueError: If the file holds a molecule record (``$MFMT``), a ``$DATUM``
            without a ``$DTYPE``, or text outside any record or field.
    """
    lines = text.splitlines()
    starts = [index for index, line in enumerate(lines) if line.startswith("$RFMT")]
    for index, line in enumerate(lines[: starts[0] if starts else len(lines)]):
        _check_outside_record(line, index + 1)
    return [
        _parse_record(lines[start:end], line_number=start + 1)
        for start, end in zip(starts, [*starts[1:], len(lines)], strict=True)
    ]


def _check_outside_record(line: str, line_number: int) -> None:
    """Raises ValueError unless a line before the first record is header or blank."""
    if line.startswith("$MFMT"):
        raise ValueError(f"line {line_number}: molecule records are not reactions")
    if line.startswith("$DTYPE"):
        raise ValueError(f"line {line_number}: $DTYPE outside a record")
    if line.strip() and not line.startswith(("$RDFILE", "$DATM")):
        raise ValueError(f"line {line_number}: unexpected line {line!r}")


def _parse_record(lines: Sequence[str], line_number: int) -> RDfileRecord:
    """Parses one RDfile record: its ``$RFMT`` line, RXN block, and data fields.

    Args:
        lines: The record's lines, from its ``$RFMT`` line up to the next record.
        line_number: Line number of the ``$RFMT`` line, counted from 1.

    Returns:
        The record.

    Raises:
        ValueError: On a molecule record, a ``$DATUM`` without a ``$DTYPE``, or text
            outside the RXN block and the data fields.
    """
    record = RDfileRecord(line_number=line_number)
    tokens = lines[0].split()
    if len(tokens) >= 3 and tokens[1] in REGISTRY_DETAILS:
        record.registry = (tokens[1], tokens[2])
    body = lines[1:]
    data_start = next(
        (
            index
            for index, line in enumerate(body)
            if line.startswith(("$DTYPE", "$DATUM", "$MFMT"))
        ),
        len(body),
    )
    rxn_lines = list(body[:data_start])
    while rxn_lines and not rxn_lines[-1].strip():
        rxn_lines.pop()
    while rxn_lines and not rxn_lines[0].strip():
        rxn_lines.pop(0)
    if rxn_lines and not rxn_lines[0].startswith("$RXN"):
        raise ValueError(f"line {line_number + 1}: unexpected line {rxn_lines[0]!r}")
    record.rxn_block = "".join(f"{line}\n" for line in rxn_lines)
    field: str | None = None
    datum: list[str] | None = None
    for index, line in enumerate(body[data_start:], start=line_number + 1 + data_start):
        if line.startswith("$MFMT"):
            raise ValueError(f"line {index}: molecule records are not reactions")
        if line.startswith("$DTYPE"):
            if field is not None:
                record.data.append((field, "\n".join(datum or []).rstrip()))
            field, datum = line.removeprefix("$DTYPE").strip(), None
        elif line.startswith("$DATUM"):
            if field is None or datum is not None:
                raise ValueError(f"line {index}: $DATUM without a $DTYPE")
            datum = [line.removeprefix("$DATUM").strip()]
        elif datum is not None:
            datum.append(line)
        elif line.strip():
            raise ValueError(f"line {index}: unexpected line {line!r}")
    if field is not None:
        record.data.append((field, "\n".join(datum or []).rstrip()))
    return record


def _field_key(field: str) -> str:
    """Returns the part of a data field name that says what it holds.

    ``RXN:VARIATION(1):YIELD`` reads as ``YIELD``.
    """
    return _FIELD_INDEX_PATTERN.sub("", field.rsplit(":", 1)[-1]).strip().upper()


def _map_doi(message: reaction_pb2.Reaction, value: str) -> None:
    """Sets ``provenance.doi``; raises ValueError if ``value`` holds no DOI."""
    message.provenance.doi = message_helpers.parse_doi(value)


def _map_yield(message: reaction_pb2.Reaction, value: str) -> None:
    """Records a percentage yield on the only product; raises ValueError otherwise."""
    products = [product for outcome in message.outcomes for product in outcome.products]
    if len(products) != 1:
        raise ValueError("a yield belongs to one product")
    match = _PERCENTAGE_PATTERN.fullmatch(value.strip())
    if not match:
        raise ValueError(f"not a percentage: {value!r}")
    measurement = products[0].measurements.add(
        type=reaction_pb2.ProductMeasurement.YIELD
    )
    measurement.percentage.value = float(match.group(1))


def _map_temperature(message: reaction_pb2.Reaction, value: str) -> None:
    """Sets the temperature setpoint; raises ValueError if ``value`` is not one."""
    message.conditions.temperature.setpoint.CopyFrom(
        _resolve(value, reaction_pb2.Temperature)
    )


def _map_time(message: reaction_pb2.Reaction, value: str) -> None:
    """Sets the outcome's reaction time; raises ValueError if ``value`` is not one."""
    message.outcomes[0].reaction_time.CopyFrom(_resolve(value, reaction_pb2.Time))


def _resolve(value: str, message_type: type[UnitMessageT]) -> UnitMessageT:
    """Resolves a value with units into a message of ``message_type``.

    Args:
        value: A value with units, such as ``25 C``.
        message_type: The unit message the value must resolve to.

    Returns:
        The resolved message.

    Raises:
        ValueError: If the value has no units ``units.UnitResolver`` recognizes, or they
            measure something other than ``message_type``.
    """
    try:
        resolved = _UNIT_RESOLVER.resolve(value)
    except KeyError as error:
        raise ValueError(f"unrecognized units: {value!r}") from error
    if not isinstance(resolved, message_type):
        # A value of the wrong kind is bad input, not a programming error.
        raise ValueError(f"not a {message_type.__name__}: {value!r}")  # noqa: TRY004
    return resolved


_FIELD_MAPPERS: dict[str, Callable[[reaction_pb2.Reaction, str], None]] = {
    "DOI": _map_doi,
    "YIELD": _map_yield,
    "TEMPERATURE": _map_temperature,
    "TIME": _map_time,
}


def _map_data(message: reaction_pb2.Reaction, data: Sequence[tuple[str, str]]) -> None:
    """Maps RDfile data fields onto a Reaction, keeping the rest as metadata.

    Args:
        message: Reaction built from the record's RXN block; modified in place.
        data: ``(field name, datum)`` pairs from the record.
    """
    key_counts = Counter(_field_key(field) for field, _ in data)
    for field, value in data:
        if not value:
            continue
        key = _field_key(field)
        mapper = _FIELD_MAPPERS.get(key)
        if mapper is not None and key_counts[key] == 1:
            try:
                mapper(message, value)
                continue
            except ValueError as error:
                logger.debug("Keeping %s as metadata: %s", field, error)
        name = field
        suffix = 2
        while name in message.provenance.reaction_metadata:
            name = f"{field} ({suffix})"
            suffix += 1
        message.provenance.reaction_metadata[name].string_value = value


def reaction_from_rdfile_record(record: RDfileRecord) -> reaction_pb2.Reaction:
    """Builds a skeleton Reaction from an RDfile record.

    Args:
        record: A record from :func:`parse_rdfile`.

    Returns:
        The Reaction from :func:`reaction_from_rxn_block`, with the record's registry
        number as a ``CUSTOM`` identifier and its data fields mapped or kept as
        metadata.

    Raises:
        ValueError: If the record has no RXN block or RDKit cannot read it.
    """
    if not record.rxn_block:
        raise ValueError("record has no RXN block")
    message = reaction_from_rxn_block(record.rxn_block)
    if record.registry is not None:
        kind, number = record.registry
        message.identifiers.add(
            type=reaction_pb2.ReactionIdentifier.CUSTOM,
            details=REGISTRY_DETAILS[kind],
            value=number,
        )
    _map_data(message, record.data)
    return message


def read_rxn_file(path: str | pathlib.Path) -> list[reaction_pb2.Reaction]:
    """Reads an RXN file or an RDfile, telling them apart by content.

    Args:
        path: File to read.

    Returns:
        One skeleton Reaction per RXN block.

    Raises:
        ValueError: If the file is neither format or a reaction in it cannot be read;
            the message names the record.
    """
    text = pathlib.Path(path).read_text(encoding="utf-8")
    first_line = next((line for line in text.splitlines() if line.strip()), "")
    if first_line.startswith("$RXN"):
        try:
            # RDKit wants the $RXN line first; blank lines above it are not part of it.
            return [reaction_from_rxn_block(text[text.index(first_line) :])]
        except ValueError as error:
            raise ValueError(f"{path}: {error}") from error
    if not first_line.startswith(("$RDFILE", "$RFMT")):
        raise ValueError(f"{path}: not an RXN file or RDfile")
    try:
        records = parse_rdfile(text)
    except ValueError as error:
        raise ValueError(f"{path}, {error}") from error
    reactions = []
    for record in records:
        try:
            reactions.append(reaction_from_rdfile_record(record))
        except ValueError as error:
            raise ValueError(
                f"{path}, record at line {record.line_number}: {error}"
            ) from error
    return reactions


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------


def _kekulized(mol: Chem.Mol) -> Chem.Mol:
    """Returns a sanitized, Kekule copy of a template, or a plain copy if that fails.

    RDKit's RXN writer writes a template as it holds it, and the reaction parser leaves
    aromatic bonds as aromatic, which a molfile can only write as query bond type 4.
    """
    copy = Chem.Mol(mol)
    try:
        Chem.SanitizeMol(copy)
        Chem.Kekulize(copy, clearAromaticFlags=True)
    except (ValueError, RuntimeError):
        return Chem.Mol(mol)
    return copy


def rxn_block_from_reaction(reaction: reaction_pb2.Reaction) -> str:
    """Writes a Reaction as a V2000 RXN block, with the ``reaction_id`` as its name.

    Only structures and reaction roles are written; see the module docstring for what is
    lost. Agents, when there are any, go in a third count on the counts line.

    Args:
        reaction: Reaction message.

    Returns:
        The RXN block, starting with ``$RXN``.

    Raises:
        ValueError: If the reaction has no reaction SMILES to write; see
            :func:`convert_reaction_smiles.reaction_smiles_for_export`.
    """
    reaction_smiles = convert_reaction_smiles.reaction_smiles_for_export(reaction)
    parsed = convert_reaction_smiles.parse_reaction_smiles(reaction_smiles)
    written = rdChemReactions.ChemicalReaction()
    for add, templates in (
        (written.AddReactantTemplate, parsed.GetReactants()),
        (written.AddAgentTemplate, parsed.GetAgents()),
        (written.AddProductTemplate, parsed.GetProducts()),
    ):
        for template in templates:
            add(_kekulized(template))
    # A counts line with a third, agent, count is an extension; without agents the
    # standard two-count line reads everywhere.
    rxn_block = rdChemReactions.ReactionToRxnBlock(
        written, separateAgents=bool(written.GetNumAgentTemplates())
    )
    lines = rxn_block.split("\n")
    lines[1] = reaction.reaction_id
    return "\n".join(lines)


def write_rxn_file(
    reactions: Sequence[reaction_pb2.Reaction], path: str | pathlib.Path
) -> int:
    """Writes reactions as a single RXN file (``.rxn``) or an RDfile (anything else).

    In an RDfile, reactions that cannot be written are skipped with a warning.

    Args:
        reactions: Reactions to write; exactly one for an RXN file.
        path: Output file.

    Returns:
        The number of reactions written.

    Raises:
        ValueError: If an RXN file is asked for with other than one reaction, or that
            reaction cannot be written.
    """
    path = pathlib.Path(path)
    if path.suffix.lower() == ".rxn":
        if len(reactions) != 1:
            raise ValueError(
                f"an RXN file holds one reaction, not {len(reactions)}; write an .rdf "
                "RDfile instead"
            )
        text = rxn_block_from_reaction(reactions[0])
        count = 1
    else:
        timestamp = datetime.datetime.now(datetime.UTC).strftime("%m/%d/%y %H:%M")
        chunks = [f"$RDFILE 1\n$DATM    {timestamp}\n"]
        for reaction in reactions:
            try:
                chunks.append(f"$RFMT\n{rxn_block_from_reaction(reaction)}")
            except ValueError as error:
                logger.warning(
                    "Skipping %s: %s", reaction.reaction_id or "a reaction", error
                )
        text = "".join(chunks)
        count = len(chunks) - 1
    with atomic_io.atomic_path(path) as temp_path:
        pathlib.Path(temp_path).write_text(text, encoding="utf-8")
    return count


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert between ORD Datasets and MDL RXN files or RDfiles."
    )
    convert_reaction_smiles.add_conversion_arguments(parser)
    return parser.parse_args(argv)


def main(args: argparse.Namespace) -> None:
    """Entry point for the RXN and RDfile converter."""
    convert_reaction_smiles.run(
        args, read=read_rxn_file, write=write_rxn_file, format_name="RXN/RDfile"
    )


if __name__ == "__main__":
    main(parse_args())

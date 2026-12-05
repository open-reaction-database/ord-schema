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

"""Reads and writes SURF, the Simple User-Friendly Reaction Format.

SURF is a tab-separated table with one reaction per row: constant columns for the
reaction's identifiers, provenance, and conditions, then numbered columns for each
component and product (``startingmat_1_smiles``, ``solvent_2_fraction``,
``product_1_yield``). It is described in Nippa et al., "Simple User-Friendly Reaction
Format," Mol. Inf. 2025, 44, e202400361 (https://doi.org/10.1002/minf.202400361).
Column names and their conventions follow the reference implementation at
https://github.com/alexarnimueller/surf (MIT license), release v1.0.0
(https://doi.org/10.5281/zenodo.13969986), which is the version implemented here.

Each row is one ``Reaction``. A component's equivalents become moles through
``scale_mol``, and a solvent's fraction becomes a volume through
``concentration_mol_l``, as in the reference implementation's UDM export, so a SURF
file and its UDM export read through ``convert_udm_to_ord`` describe the same
compounds, roles, and amounts. Values that have no structural home in ORD are logged.

Export writes the part of a ``Reaction`` that SURF can hold and counts every field the
file would not give back on import.
"""

import collections
import csv
import dataclasses
import logging
import math
import os
import pathlib
import re
from collections.abc import Callable, Iterable, Iterator, Mapping
from typing import TypeVar

from google.protobuf import message as protobuf_message

import ord_schema
from ord_schema import message_helpers, units, updates
from ord_schema.proto import dataset_pb2, reaction_pb2

logger = logging.getLogger(__name__)

_UNIT_RESOLVER = units.UnitResolver()

_ReactionRole = reaction_pb2.ReactionRole.ReactionRoleType
_Atmosphere = reaction_pb2.PressureConditions.Atmosphere
_Stirring = reaction_pb2.StirringConditions
_Analysis = reaction_pb2.Analysis
_Identifier = reaction_pb2.CompoundIdentifier

# Cell text the reference implementation's reader (pandas.read_csv) treats as empty.
_MISSING = frozenset(
    {
        "",
        "#N/A",
        "#N/A N/A",
        "#NA",
        "-1.#IND",
        "-1.#QNAN",
        "-NaN",
        "-nan",
        "1.#IND",
        "1.#QNAN",
        "<NA>",
        "N/A",
        "NA",
        "NULL",
        "NaN",
        "None",
        "n/a",
        "nan",
        "null",
    }
)

# Constant columns in the order SURF writes them.
_LEADING_COLUMNS = (
    "rxn_id",
    "source_id",
    "source_type",
    "rxn_date",
    "rxn_type",
    "rxn_name",
    "rxn_tech",
    "temperature_deg_c",
    "time_h",
    "atmosphere",
    "stirring_shaking",
    "scale_mol",
    "concentration_mol_l",
)
_TRAILING_COLUMNS = ("provenance", "comment", "procedure")
# The constant columns of the reference template, which an export always writes.
_TEMPLATE_COLUMNS = frozenset(
    {
        "rxn_id",
        "source_id",
        "source_type",
        "rxn_type",
        "temperature_deg_c",
        "time_h",
        "atmosphere",
        "stirring_shaking",
        "scale_mol",
        "concentration_mol_l",
        "provenance",
        "procedure",
    }
)

_COMPONENT_COLUMN = re.compile(
    r"(startingmat|reagent|catalyst|ligand|additive|solvent|standard|product)_([1-9]\d*)_([a-z]+)"
)

# Input prefixes in the order their components are added to the reaction. ORD has no
# ligand or additive role; the reference implementation records both as reagents.
_INPUT_ROLES: dict[str, int] = {
    "startingmat": _ReactionRole.REACTANT,
    "reagent": _ReactionRole.REAGENT,
    "catalyst": _ReactionRole.CATALYST,
    "ligand": _ReactionRole.REAGENT,
    "additive": _ReactionRole.REAGENT,
    "solvent": _ReactionRole.SOLVENT,
    "standard": _ReactionRole.INTERNAL_STANDARD,
}
_EXPORT_PREFIXES: dict[int, str] = {
    _ReactionRole.REACTANT: "startingmat",
    _ReactionRole.REAGENT: "reagent",
    _ReactionRole.CATALYST: "catalyst",
    _ReactionRole.SOLVENT: "solvent",
    _ReactionRole.INTERNAL_STANDARD: "standard",
}

_IDENTIFIER_FIELDS: dict[str, int] = {
    "smiles": _Identifier.SMILES,
    "inchi": _Identifier.INCHI,
    "cas": _Identifier.CAS_NUMBER,
    "name": _Identifier.NAME,
}
_INPUT_FIELDS = frozenset({"eq", "lot"})
_SOLVENT_FIELDS = frozenset({"fraction", "lot"})
_PRODUCT_FIELDS = frozenset({"yield", "yieldtype", "ms", "nmr"})

# One input holds every component: SURF records no addition order or grouping, so
# separate inputs would claim separate additions. The key matches convert_udm_to_ord.
_INPUT_KEY = "combined"

# Amounts are written in the units the reference implementation's UDM export uses.
_MOLES_UNIT = "mmol"
_VOLUME_UNIT = "mL"
_MOLES_PER_UNIT = 1e-3
_LITERS_PER_UNIT = 1e-3

# How far solvent fractions may sum from 1 before a warning; fractions are often
# written to three decimal places.
_FRACTION_TOLERANCE = 1e-3

# The reference implementation reads yields as fractions when no product_1_yield
# exceeds this value; here it only prompts a warning.
_FRACTION_YIELD_LIMIT = 3.0

_UNSPECIFIED_TEXT = frozenset({"unspecified", "unknown"})
_AMBIENT_TEXT = frozenset({"rt", "r.t.", "room temperature", "ambient"})

_ATMOSPHERES: dict[str, int] = {
    name.lower(): value
    for name, value in _Atmosphere.AtmosphereType.items()
    if name not in ("UNSPECIFIED", "CUSTOM")
} | {
    "n2": _Atmosphere.NITROGEN,
    "ar": _Atmosphere.ARGON,
    "o2": _Atmosphere.OXYGEN,
    "h2": _Atmosphere.HYDROGEN,
    "co": _Atmosphere.CARBON_MONOXIDE,
    "co2": _Atmosphere.CARBON_DIOXIDE,
    "ch4": _Atmosphere.METHANE,
    "nh3": _Atmosphere.AMMONIA,
    "o3": _Atmosphere.OZONE,
    "c2h4": _Atmosphere.ETHYLENE,
    "c2h2": _Atmosphere.ACETYLENE,
}
_STIRRING_METHODS: dict[str, int] = {
    name.lower(): value
    for name, value in _Stirring.StirringMethodType.items()
    if name not in ("UNSPECIFIED", "CUSTOM")
} | {
    "shaking": _Stirring.AGITATION,
    "shaken": _Stirring.AGITATION,
}

# Yield types SURF writes that are not AnalysisType names.
_YIELD_ANALYSES: dict[str, int] = {
    "isolated": _Analysis.WEIGHT,
    "hplc": _Analysis.LC,
    "uplc": _Analysis.LC,
    "uhplc": _Analysis.LC,
}
# AnalysisType names a yield type may be written as.
_ANALYSIS_NAMES = frozenset(_Analysis.AnalysisType.keys()) - {"UNSPECIFIED", "CUSTOM"}
_NMR_ANALYSES = frozenset({_Analysis.NMR_1H, _Analysis.NMR_13C, _Analysis.NMR_OTHER})
_MS_ANALYSES = frozenset(
    {_Analysis.MS, _Analysis.HRMS, _Analysis.MSMS, _Analysis.LCMS, _Analysis.GCMS}
)
# A leading nucleus such as "1H" in "1H NMR (400 MHz, CDCl3)" or "13C{1H} NMR".
_NMR_NUCLEUS = re.compile(r"\s*(\d+)\s*([A-Z][a-z]?)")

_EMAIL = re.compile(r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+")
_ORCID = re.compile(r"\b\d{4}-\d{4}-\d{4}-\d{3}[\dX]\b")
# CAS registry numbers; spreadsheets often pad the check digit to two places.
_CAS_NUMBER = re.compile(r"(\d{2,7})-(\d{2})-0?(\d)")

_REACTION_TYPE_DETAILS = {
    "rxn_type": "SURF rxn_type",
    "rxn_name": "SURF rxn_name",
}
# Constant columns kept as provenance.reaction_metadata entries under their own names.
_METADATA_COLUMNS = ("source_id", "source_type", "rxn_tech")


class _Findings:
    """Collects data-quality warnings and logs each one once with its row count."""

    def __init__(self) -> None:
        self._rows: dict[str, list[str]] = {}

    def add(self, message: str, row: str) -> None:
        """Records that ``row`` raised ``message``."""
        self._rows.setdefault(message, []).append(row)

    def log(self) -> None:
        """Logs one warning per message, naming the first row it came from."""
        for message, rows in self._rows.items():
            noun = "row" if len(rows) == 1 else "rows"
            logger.warning("%s (%d %s; first: %s)", message, len(rows), noun, rows[0])


@dataclasses.dataclass(frozen=True)
class _ImportOptions:
    """Choices that apply to every row of a SURF file."""

    yields_as_fractions: bool
    depositor: reaction_pb2.Person | None
    created_date: str


@dataclasses.dataclass(frozen=True)
class _Layout:
    """Where each kind of column sits in a SURF header."""

    constants: frozenset[str]
    # (prefix, index) -> field -> column name, in header order.
    components: dict[tuple[str, int], dict[str, str]]


# ---------------------------------------------------------------------------
# SURF -> ORD
# ---------------------------------------------------------------------------


def read_surf(
    filename: str | os.PathLike[str],
    *,
    name: str = "",
    description: str = "",
    depositor: reaction_pb2.Person | None = None,
    created_date: str = "",
    yields_as_fractions: bool = False,
) -> dataset_pb2.Dataset:
    """Reads a SURF file into a Dataset with one Reaction per row.

    Args:
        filename: Path to a tab-separated SURF file.
        name: Dataset name.
        description: Dataset description.
        depositor: Person recorded as ``record_created.person`` on reactions whose
            ``provenance`` cell names no one.
        created_date: ``record_created.time`` for every reaction.
        yields_as_fractions: Whether yields are fractions of 1 rather than the
            percentages SURF specifies.

    Returns:
        The Dataset.

    Raises:
        ValueError: If the header repeats a column name.
    """
    with pathlib.Path(filename).open(encoding="utf-8-sig", newline="") as f:
        return surf_to_dataset(
            f,
            name=name,
            description=description,
            depositor=depositor,
            created_date=created_date,
            yields_as_fractions=yields_as_fractions,
        )


def surf_to_dataset(
    lines: Iterable[str],
    *,
    name: str = "",
    description: str = "",
    depositor: reaction_pb2.Person | None = None,
    created_date: str = "",
    yields_as_fractions: bool = False,
) -> dataset_pb2.Dataset:
    """Converts the lines of a SURF table into a Dataset; see :func:`read_surf`.

    Args:
        lines: Lines of tab-separated text, header first.
        name: Dataset name.
        description: Dataset description.
        depositor: Person recorded as ``record_created.person`` on reactions whose
            ``provenance`` cell names no one.
        created_date: ``record_created.time`` for every reaction.
        yields_as_fractions: Whether yields are fractions of 1 rather than the
            percentages SURF specifies.

    Returns:
        The Dataset.

    Raises:
        ValueError: If the header repeats a column name.
    """
    reader = csv.reader(lines, delimiter="\t")
    header = [column.strip().lower() for column in next(reader, [])]
    repeated = sorted(
        column for column, count in collections.Counter(header).items() if count > 1
    )
    if repeated:
        raise ValueError(f"SURF header repeats columns: {', '.join(repeated)}")
    layout = _layout(header)
    options = _ImportOptions(
        yields_as_fractions=yields_as_fractions,
        depositor=depositor,
        created_date=created_date,
    )
    findings = _Findings()
    reactions = []
    yields: list[float] = []
    for line_number, cells in enumerate(reader, start=2):
        if len(cells) > len(header) and any(
            cell.strip() for cell in cells[len(header) :]
        ):
            findings.add(
                "Cells beyond the last header column were dropped",
                f"line {line_number}",
            )
        row = {
            column: cell.strip()
            for column, cell in zip(header, cells, strict=False)
            if column and cell.strip() not in _MISSING
        }
        if not row:
            continue
        reaction = _row_to_reaction(
            row, layout, options, findings, line_number=line_number
        )
        reactions.append(reaction)
        yields.extend(
            value
            for column, text in row.items()
            if column.startswith("product_")
            and column.endswith("_yield")
            and (value := _number(text)) is not None
        )
    findings.log()
    _check_yield_scale(yields, yields_as_fractions=yields_as_fractions)
    return dataset_pb2.Dataset(name=name, description=description, reactions=reactions)


def _layout(header: list[str]) -> _Layout:
    """Sorts header columns into constants and components, warning about the rest."""
    constants = set()
    components: dict[tuple[str, int], dict[str, str]] = {}
    unknown = []
    for column in header:
        if not column:
            continue
        if column in _LEADING_COLUMNS or column in _TRAILING_COLUMNS:
            constants.add(column)
            continue
        match = _COMPONENT_COLUMN.fullmatch(column)
        if match is None:
            unknown.append(column)
            continue
        prefix, index, field = match.group(1), int(match.group(2)), match.group(3)
        if prefix == "product":
            allowed = _PRODUCT_FIELDS | _IDENTIFIER_FIELDS.keys()
        elif prefix == "solvent":
            allowed = _SOLVENT_FIELDS | _IDENTIFIER_FIELDS.keys()
        else:
            allowed = _INPUT_FIELDS | _IDENTIFIER_FIELDS.keys()
        if field not in allowed:
            unknown.append(column)
            continue
        components.setdefault((prefix, index), {})[field] = column
    if unknown:
        logger.warning(
            "Columns that SURF does not define were dropped: %s", ", ".join(unknown)
        )
    if any(prefix in ("ligand", "additive") for prefix, _ in components):
        logger.warning(
            "ORD has no ligand or additive role: ligand_N and additive_N components "
            "are recorded as REAGENT, and export writes them as reagent_N."
        )
    return _Layout(constants=frozenset(constants), components=components)


def _check_yield_scale(yields: list[float], *, yields_as_fractions: bool) -> None:
    """Warns when the yields look like the other scale from the one being read."""
    if not yields:
        return
    largest = max(yields)
    if not yields_as_fractions and largest <= _FRACTION_YIELD_LIMIT:
        logger.warning(
            "No yield exceeds %g, but SURF records yields in percent; if these are "
            "fractions of 1, read them with yields_as_fractions "
            "(--yields-as-fractions).",
            _FRACTION_YIELD_LIMIT,
        )
    elif yields_as_fractions and largest > _FRACTION_YIELD_LIMIT:
        logger.warning(
            "Yields were read as fractions of 1, but one is %g.",
            largest,
        )


def _row_to_reaction(
    row: Mapping[str, str],
    layout: _Layout,
    options: _ImportOptions,
    findings: _Findings,
    *,
    line_number: int,
) -> reaction_pb2.Reaction:
    """Converts one SURF row into a Reaction."""
    reaction = reaction_pb2.Reaction()
    rxn_id = row.get("rxn_id", "")
    label = rxn_id or f"line {line_number}"
    if rxn_id:
        reaction.identifiers.add(
            type=reaction_pb2.ReactionIdentifier.CUSTOM,
            details=updates.SUBMITTED_REACTION_ID_DETAILS,
            value=rxn_id,
        )
    else:
        findings.add("Row has no rxn_id", label)
    for column, details in _REACTION_TYPE_DETAILS.items():
        if column in row:
            reaction.identifiers.add(
                type=reaction_pb2.ReactionIdentifier.REACTION_TYPE,
                details=details,
                value=row[column],
            )
    _map_provenance(row, reaction, options, findings, label)
    _map_conditions(row, reaction, findings, label)
    _map_inputs(row, layout, reaction, findings, label)
    _map_outcome(row, layout, reaction, options, findings, label)
    if "procedure" in row:
        reaction.notes.procedure_details = row["procedure"]
    if "comment" in row:
        reaction.observations.add(comment=row["comment"])
    return reaction


def _map_provenance(
    row: Mapping[str, str],
    reaction: reaction_pb2.Reaction,
    options: _ImportOptions,
    findings: _Findings,
    label: str,
) -> None:
    """Maps sources, the reaction date, and the provenance cell."""
    provenance = reaction.provenance
    source_id = row.get("source_id", "")
    source_type = row.get("source_type", "")
    if source_id:
        field, value = _source_reading(source_id, source_type)
        if field == "source_id":
            _set_metadata(reaction, "source_id", value)
        else:
            setattr(provenance, field, value)
    for column in ("source_type", "rxn_tech"):
        if column in row:
            _set_metadata(reaction, column, row[column])
    if "rxn_date" in row:
        provenance.experiment_start.value = row["rxn_date"]
    person = None
    if "provenance" in row:
        person = _provenance_person(row["provenance"])
        if person is None:
            provenance.record_created.details = row["provenance"]
            findings.add(
                "provenance has no email address to separate a name from an "
                "organization; it is kept as record_created.details",
                label,
            )
    if person is None:
        person = options.depositor
    if person is not None:
        provenance.record_created.person.CopyFrom(person)
    if options.created_date:
        provenance.record_created.time.value = options.created_date
    provenance.is_mined = False


def _source_reading(source_id: str, source_type: str) -> tuple[str, str]:
    """Returns the provenance field a source_id cell is read into, and its value.

    Args:
        source_id: Text of the source_id cell.
        source_type: Text of the source_type cell, which marks a patent.

    Returns:
        The field, ``doi``, ``publication_url``, or ``patent``, or ``source_id`` for
        the reaction_metadata entry of that name; and the value it holds, which for
        a DOI is the bare DOI.
    """
    doi = _doi(source_id)
    if doi:
        return "doi", doi
    if source_id.lower().startswith(("http://", "https://")):
        return "publication_url", source_id
    if "patent" in source_type.lower():
        return "patent", source_id
    return "source_id", source_id


def _doi(text: str) -> str:
    """Returns the DOI in ``text``, or an empty string when it holds none."""
    if "10." not in text:
        return ""
    try:
        return message_helpers.parse_doi(text)
    except ValueError:
        return ""


def _set_metadata(reaction: reaction_pb2.Reaction, column: str, value: str) -> None:
    """Keeps a constant column as a reaction_metadata string under its own name."""
    data = reaction.provenance.reaction_metadata[column]
    data.string_value = value
    data.description = f"SURF {column}"


def _provenance_person(text: str) -> reaction_pb2.Person | None:
    """Splits a provenance cell written as "name email ORCID organization".

    Args:
        text: Text of the provenance cell.

    Returns:
        The person, or None when the cell has no email address, which is what
        separates the name before it from the organization after it.
    """
    email = _EMAIL.search(text)
    if email is None:
        return None
    orcid = _ORCID.search(text)
    before, after = text[: email.start()], text[email.end() :]
    if orcid is not None:
        before = before.replace(orcid.group(), " ")
        after = after.replace(orcid.group(), " ")
    return reaction_pb2.Person(
        name=" ".join(before.split()),
        email=email.group(),
        orcid=orcid.group() if orcid else "",
        organization=" ".join(after.split()),
    )


def _map_conditions(
    row: Mapping[str, str],
    reaction: reaction_pb2.Reaction,
    findings: _Findings,
    label: str,
) -> None:
    """Maps temperature, atmosphere, and stirring."""
    conditions = reaction.conditions
    if "temperature_deg_c" in row:
        text = row["temperature_deg_c"]
        lowered = text.lower()
        temperature = _resolve(text, "degC", reaction_pb2.Temperature)
        if temperature is not None:
            conditions.temperature.setpoint.CopyFrom(temperature)
        elif lowered in _AMBIENT_TEXT:
            conditions.temperature.control.type = (
                reaction_pb2.TemperatureConditions.TemperatureControl.AMBIENT
            )
        elif lowered == "reflux":
            conditions.reflux = True
        else:
            _keep_in_details(reaction, "temperature_deg_c", text, findings, label)
    if "atmosphere" in row:
        text = row["atmosphere"]
        key = _keyword(text)
        if key in _ATMOSPHERES:
            conditions.pressure.atmosphere.type = _ATMOSPHERES[key]
        elif key not in _UNSPECIFIED_TEXT:
            conditions.pressure.atmosphere.type = _Atmosphere.CUSTOM
            conditions.pressure.atmosphere.details = text
    if "stirring_shaking" in row:
        text = row["stirring_shaking"]
        key = _keyword(text)
        if key in _STIRRING_METHODS:
            conditions.stirring.type = _STIRRING_METHODS[key]
        elif key not in _UNSPECIFIED_TEXT:
            conditions.stirring.type = _Stirring.CUSTOM
            conditions.stirring.details = text


def _keyword(text: str) -> str:
    """Lowercases a vocabulary cell and turns spaces and hyphens into underscores."""
    return re.sub(r"[\s-]+", "_", text.strip().lower())


def _resolve(
    text: str, default_unit: str, message_type: type[ord_schema.UnitMessage]
) -> ord_schema.UnitMessage | None:
    """Parses a number or range in the column's unit, or a value with its own unit.

    Args:
        text: Cell text such as "60", "25-100", or "30 min".
        default_unit: Unit spelling the column header implies.
        message_type: Message the value must resolve to.

    Returns:
        The message, or None when the text is not a value of that type.
    """
    for candidate in (f"{text} {default_unit}", text):
        try:
            message = _UNIT_RESOLVER.resolve(candidate, allow_range=True)
        except (KeyError, ValueError):
            continue
        if isinstance(message, message_type):
            return message
    return None


def _keep_in_details(
    reaction: reaction_pb2.Reaction,
    column: str,
    text: str,
    findings: _Findings,
    label: str,
) -> None:
    """Keeps a cell that has no structural mapping in conditions.details."""
    entry = f"{column}: {text}"
    if reaction.conditions.details:
        reaction.conditions.details += f"; {entry}"
    else:
        reaction.conditions.details = entry
    findings.add(f"{column} {text!r} is not a value; kept in conditions.details", label)


def _number(text: str) -> float | None:
    """Returns ``text`` as a finite, non-negative float, or None."""
    try:
        value = float(text)
    except ValueError:
        return None
    if not math.isfinite(value) or value < 0:
        return None
    return value


def _quantity(value: float, unit: str) -> ord_schema.UnitMessage:
    """Builds the united message for ``value`` in ``unit``."""
    message_type, unit_value = _UNIT_RESOLVER.resolve_unit(unit)
    return message_type(value=value, units=unit_value)


def _map_inputs(
    row: Mapping[str, str],
    layout: _Layout,
    reaction: reaction_pb2.Reaction,
    findings: _Findings,
    label: str,
) -> None:
    """Maps every non-product component into one input, in role order."""
    scale = _positive(row, "scale_mol", findings, label)
    concentration = _positive(row, "concentration_mol_l", findings, label)
    groups = sorted(
        (
            (list(_INPUT_ROLES).index(prefix), index, prefix, columns)
            for (prefix, index), columns in layout.components.items()
            if prefix != "product"
        ),
    )
    solvents = sum(
        1
        for _, _, prefix, columns in groups
        if prefix == "solvent" and _has_identifier(row, columns)
    )
    fractions = [
        fraction
        for _, _, prefix, columns in groups
        if prefix == "solvent"
        and "fraction" in columns
        and columns["fraction"] in row
        and (fraction := _number(row[columns["fraction"]])) is not None
    ]
    if fractions and not math.isclose(sum(fractions), 1, abs_tol=_FRACTION_TOLERANCE):
        findings.add(
            "Solvent fractions do not sum to 1; each volume is its fraction of the "
            "reaction volume as written",
            label,
        )
    has_solvent_volume = False
    used_scale = False
    for _, index, prefix, columns in groups:
        values = {
            field: row[column] for field, column in columns.items() if column in row
        }
        if not values:
            continue
        if not _has_identifier(row, columns):
            findings.add(
                f"{prefix}_{index} has values but no SMILES, InChI, CAS number, or "
                "name; it was dropped",
                label,
            )
            continue
        component = reaction.inputs[_INPUT_KEY].components.add()
        _add_identifiers(component, prefix, index, values, findings, label)
        component.reaction_role = _INPUT_ROLES[prefix]
        if "lot" in values:
            component.source.lot = values["lot"]
        if prefix == "solvent":
            has_solvent_volume |= _solvent_amount(
                component,
                values.get("fraction"),
                scale=scale,
                concentration=concentration,
                solvents=solvents,
                column=f"solvent_{index}_fraction",
                findings=findings,
                label=label,
            )
        else:
            used_scale |= _equivalents_amount(
                component,
                values.get("eq"),
                scale=scale,
                column=f"{prefix}_{index}_eq",
                findings=findings,
                label=label,
            )
    if scale is not None and not (used_scale or has_solvent_volume):
        findings.add(
            "scale_mol was dropped: no component has equivalents to apply it to", label
        )
    if concentration is not None and not has_solvent_volume:
        findings.add(
            "concentration_mol_l was dropped: no solvent volume was computed from it",
            label,
        )


def _positive(
    row: Mapping[str, str], column: str, findings: _Findings, label: str
) -> float | None:
    """Returns a positive number from ``column``, warning when the cell is not one."""
    if column not in row:
        return None
    value = _number(row[column])
    if value is None or value == 0:
        findings.add(
            f"{column} {row[column]!r} is not a positive number; ignored", label
        )
        return None
    return value


def _has_identifier(row: Mapping[str, str], columns: Mapping[str, str]) -> bool:
    """Whether a component's row holds any identifier."""
    return any(
        columns.get(field) in row for field in _IDENTIFIER_FIELDS if field in columns
    )


def _add_identifiers(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    prefix: str,
    index: int,
    values: Mapping[str, str],
    findings: _Findings,
    label: str,
) -> None:
    """Adds SMILES, InChI, CAS number, and name identifiers, in that order."""
    for field, identifier_type in _IDENTIFIER_FIELDS.items():
        text = values.get(field)
        if not text:
            continue
        if identifier_type != _Identifier.CAS_NUMBER:
            compound.identifiers.add(type=identifier_type, value=text)
            continue
        cas_number = _cas_number(text)
        if cas_number is not None:
            if cas_number != text:
                findings.add(
                    f"{prefix}_{index}_cas {text!r} has a padded check digit; "
                    f"recorded as {cas_number}",
                    label,
                )
            compound.identifiers.add(type=identifier_type, value=cas_number)
            continue
        findings.add(
            f"{prefix}_{index}_cas {text!r} is not a valid CAS number; "
            "recorded as a NAME identifier",
            label,
        )
        compound.identifiers.add(type=_Identifier.NAME, value=text)


def _cas_number(text: str) -> str | None:
    """Returns ``text`` as a CAS number whose check digit is right, or None."""
    match = _CAS_NUMBER.fullmatch(text)
    if match is None:
        return None
    digits = match.group(1) + match.group(2)
    check = sum(
        position * int(digit)
        for position, digit in enumerate(reversed(digits), start=1)
    )
    if check % 10 != int(match.group(3)):
        return None
    return f"{match.group(1)}-{match.group(2)}-{match.group(3)}"


def _equivalents_amount(
    component: reaction_pb2.Compound,
    text: str | None,
    *,
    scale: float | None,
    column: str,
    findings: _Findings,
    label: str,
) -> bool:
    """Sets moles as equivalents times scale_mol, or an unmeasured placeholder.

    Args:
        component: Component to set the amount of.
        text: Text of the component's eq cell, or None when it has none.
        scale: scale_mol, or None when the row has none.
        column: Name of the eq column, for warnings.
        findings: Collects warnings.
        label: Names the row in warnings.

    Returns:
        Whether moles were set.
    """
    if text is None:
        _unmeasured(component, "amount not reported in SURF")
        return False
    equivalents = _number(text)
    if equivalents is None:
        _unmeasured(component, f"{column} {text!r} is not a number")
        findings.add(f"{column} {text!r} is not a number", label)
        return False
    if scale is None:
        _unmeasured(component, f"{text} equivalents; scale_mol not reported")
        findings.add(
            "Equivalents without a scale_mol are kept as unmeasured-amount details",
            label,
        )
        return False
    component.amount.moles.CopyFrom(
        _quantity(equivalents * scale / _MOLES_PER_UNIT, _MOLES_UNIT)
    )
    return True


def _solvent_amount(
    component: reaction_pb2.Compound,
    text: str | None,
    *,
    scale: float | None,
    concentration: float | None,
    solvents: int,
    column: str,
    findings: _Findings,
    label: str,
) -> bool:
    """Sets a solvent's volume from its fraction of the reaction volume.

    The reaction volume is scale_mol divided by concentration_mol_l. A lone solvent
    without a fraction takes all of it.

    Args:
        component: Solvent to set the amount of.
        text: Text of the solvent's fraction cell, or None when it has none.
        scale: scale_mol, or None when the row has none.
        concentration: concentration_mol_l, or None when the row has none.
        solvents: Number of solvents in the row.
        column: Name of the fraction column, for warnings.
        findings: Collects warnings.
        label: Names the row in warnings.

    Returns:
        Whether a volume was set.
    """
    if text is None:
        fraction = 1.0 if solvents == 1 else None
        if fraction is None and scale is not None and concentration is not None:
            findings.add(
                "Solvents without a fraction share the reaction volume in unknown "
                "proportions; their amounts are unmeasured",
                label,
            )
    else:
        fraction = _number(text)
        if fraction is None:
            findings.add(f"{column} {text!r} is not a number", label)
    if fraction is None or scale is None or concentration is None:
        details = "amount not reported in SURF"
        if text is not None:
            details = f"volume fraction {text}; reaction volume not reported"
        _unmeasured(component, details)
        return False
    component.amount.volume.CopyFrom(
        _quantity(fraction * scale / concentration / _LITERS_PER_UNIT, _VOLUME_UNIT)
    )
    return True


def _unmeasured(component: reaction_pb2.Compound, details: str) -> None:
    """Records an amount SURF does not give, as ORD requires an amount."""
    component.amount.unmeasured.type = reaction_pb2.UnmeasuredAmount.CUSTOM
    component.amount.unmeasured.details = details


def _map_outcome(
    row: Mapping[str, str],
    layout: _Layout,
    reaction: reaction_pb2.Reaction,
    options: _ImportOptions,
    findings: _Findings,
    label: str,
) -> None:
    """Maps the reaction time and every product into one outcome."""
    reaction_time = None
    if "time_h" in row:
        reaction_time = _resolve(row["time_h"], "h", reaction_pb2.Time)
        if reaction_time is None:
            _keep_in_details(reaction, "time_h", row["time_h"], findings, label)
    products = sorted(
        (index, columns)
        for (prefix, index), columns in layout.components.items()
        if prefix == "product"
    )
    present = []
    for index, columns in products:
        values = {
            field: row[column] for field, column in columns.items() if column in row
        }
        if not values:
            continue
        if not _has_identifier(row, columns):
            findings.add(
                f"product_{index} has values but no SMILES, InChI, CAS number, or "
                "name; it was dropped",
                label,
            )
            continue
        present.append((index, values))
    if reaction_time is None and not present:
        return
    outcome = reaction.outcomes.add()
    if reaction_time is not None:
        outcome.reaction_time.CopyFrom(reaction_time)
    for index, values in present:
        product = outcome.products.add()
        _add_identifiers(product, "product", index, values, findings, label)
        product.reaction_role = _ReactionRole.PRODUCT
        _map_yield(outcome, product, index, values, options, findings, label)
        _map_characterization(outcome, product, index, values)


def _map_yield(
    outcome: reaction_pb2.ReactionOutcome,
    product: reaction_pb2.ProductCompound,
    index: int,
    values: Mapping[str, str],
    options: _ImportOptions,
    findings: _Findings,
    label: str,
) -> None:
    """Adds a YIELD measurement and the analysis its yield type names."""
    text = values.get("yield")
    yield_type = values.get("yieldtype", "")
    if text is None:
        if yield_type:
            findings.add(
                f"product_{index}_yieldtype without a yield was dropped", label
            )
        return
    measurement = product.measurements.add(type=reaction_pb2.ProductMeasurement.YIELD)
    value = _number(text.removesuffix("%").strip())
    if value is None:
        measurement.details = f"yield {text}"
        findings.add(
            f"product_{index}_yield {text!r} is not a number; kept in details",
            label,
        )
    else:
        measurement.percentage.value = (
            value * 100 if options.yields_as_fractions else value
        )
    if not yield_type or yield_type.lower() in _UNSPECIFIED_TEXT:
        return
    if "conversion" in yield_type.lower():
        findings.add(
            "A yieldtype naming conversion is recorded as a YIELD measurement; ORD "
            "records conversion per reaction, not per product",
            label,
        )
    key = f"product_{index}_yield"
    measurement.analysis_key = key
    analysis = outcome.analyses[key]
    analysis.details = yield_type
    analysis.type, isolated = _yield_analysis(yield_type)
    if isolated:
        analysis.is_of_isolated_species = True


def _yield_analysis(text: str) -> tuple[int, bool]:
    """Returns the analysis type a yieldtype cell names, and whether it is isolated.

    Export relies on this to tell which cell text reads back as a given analysis.

    Args:
        text: Text of a yieldtype cell other than "unknown" or "unspecified".

    Returns:
        The AnalysisType value, and whether the cell names an isolated yield.
    """
    normalized = _keyword(text).upper()
    if normalized.lower() in _YIELD_ANALYSES:
        analysis_type = _YIELD_ANALYSES[normalized.lower()]
        return analysis_type, analysis_type == _Analysis.WEIGHT
    if normalized in _ANALYSIS_NAMES:
        return _Analysis.AnalysisType.Value(normalized), False
    if "NMR" in normalized:
        return _nmr_type(text), False
    return _Analysis.CUSTOM, False


def _identity_analysis_type(field: str, text: str) -> int:
    """Returns the analysis type of a product's ``nmr`` or ``ms`` cell."""
    if field == "nmr":
        return _nmr_type(text)
    return _Analysis.HRMS if "HRMS" in text.upper() else _Analysis.MS


def _nmr_type(text: str) -> int:
    """Returns the NMR analysis type for the nucleus ``text`` starts with.

    Args:
        text: Cell text such as "1H NMR (400 MHz, CDCl3)".

    Returns:
        NMR_1H or NMR_13C for those nuclei, and otherwise NMR_OTHER, whose details
        carry the text.
    """
    match = _NMR_NUCLEUS.match(text)
    nucleus = f"{match.group(1)}{match.group(2)}" if match else ""
    if nucleus == "1H":
        return _Analysis.NMR_1H
    if nucleus == "13C":
        return _Analysis.NMR_13C
    return _Analysis.NMR_OTHER


def _map_characterization(
    outcome: reaction_pb2.ReactionOutcome,
    product: reaction_pb2.ProductCompound,
    index: int,
    values: Mapping[str, str],
) -> None:
    """Adds IDENTITY measurements for the product's NMR and MS text."""
    for field in ("nmr", "ms"):
        text = values.get(field)
        if not text:
            continue
        key = f"product_{index}_{field}"
        outcome.analyses[key].CopyFrom(
            _Analysis(type=_identity_analysis_type(field, text), details=text)
        )
        product.measurements.add(
            type=reaction_pb2.ProductMeasurement.IDENTITY, analysis_key=key
        )


# ---------------------------------------------------------------------------
# ORD -> SURF
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class SurfTable:
    """A SURF table and the fields it would not give back on import.

    Attributes:
        columns: Column names, in SURF order.
        rows: One mapping of column to cell text per reaction.
        dropped: Number of reactions that held each field path the rows do not read
            back as, such as ``setup.vessel.type``: fields SURF has no column for,
            and fields whose cell reads back as something else or not at all.
            Repeated fields and map entries are named without an index or key.
    """

    columns: list[str]
    rows: list[dict[str, str]]
    dropped: collections.Counter[str]


def write_surf(
    dataset: dataset_pb2.Dataset, filename: str | os.PathLike[str]
) -> collections.Counter[str]:
    """Writes a Dataset as a SURF file.

    Args:
        dataset: Dataset to write.
        filename: Output path.

    Returns:
        The number of reactions that held each field path the file does not read
        back as; see :class:`SurfTable`.
    """
    table = dataset_to_surf(dataset)
    with pathlib.Path(filename).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=table.columns,
            delimiter="\t",
            lineterminator="\n",
            restval="",
        )
        writer.writeheader()
        writer.writerows(table.rows)
    return table.dropped


def dataset_to_surf(dataset: dataset_pb2.Dataset) -> SurfTable:
    """Converts a Dataset into SURF rows, one per reaction.

    Equivalents are moles divided by the reaction's scale: the moles of the one
    component marked ``is_limiting``, or else of the reactant with the fewest moles.
    Solvent fractions are each solvent's share of the total solvent volume, and
    ``concentration_mol_l`` is the scale divided by that volume. SURF has no place
    for the dataset's own fields, such as its name, so a warning names those set.

    Args:
        dataset: Dataset to convert.

    Returns:
        The table, with the fields it could not hold counted in ``dropped``.
    """
    dataset_fields = [
        field.name for field, _ in dataset.ListFields() if field.name != "reactions"
    ]
    if dataset_fields:
        logger.warning(
            "SURF has no place for these Dataset fields, which were dropped: %s",
            ", ".join(dataset_fields),
        )
    rows = []
    dropped: collections.Counter[str] = collections.Counter()
    findings = _Findings()
    for index, reaction in enumerate(dataset.reactions):
        remaining = reaction_pb2.Reaction()
        remaining.CopyFrom(reaction)
        label = reaction.reaction_id or f"reaction {index}"
        rows.append(_reaction_to_row(remaining, findings, label))
        dropped.update(set(_field_paths(remaining)))
    findings.log()
    return SurfTable(columns=_columns(rows), rows=rows, dropped=dropped)


def _reaction_to_row(
    reaction: reaction_pb2.Reaction, findings: _Findings, label: str
) -> dict[str, str]:
    """Builds a SURF row, clearing from ``reaction`` every field the row reads back as.

    Args:
        reaction: Copy of the reaction to write. A field stays in it, for the dropped
            report, when SURF has no cell for it or its cell would read back as
            something else or not at all.
        findings: Collects warnings.
        label: Names the reaction in warnings.

    Returns:
        The row, from column name to cell text.
    """
    row: dict[str, str] = {}
    _export_identifiers(reaction, row, findings, label)
    _export_provenance(reaction, row)
    _export_conditions(reaction, row)
    _export_inputs(reaction, row)
    _export_outcome(reaction, row)
    procedure = _text_cell(reaction.notes.procedure_details)
    if procedure is not None:
        row["procedure"] = procedure
        reaction.notes.ClearField("procedure_details")
    comments = []
    for observation in reaction.observations:
        comment = _text_cell(observation.comment)
        if comment is not None:
            comments.append(comment)
            observation.ClearField("comment")
    if comments:
        row["comment"] = "; ".join(comments)
    return row


def _text_cell(text: str) -> str | None:
    """Returns ``text`` as a cell that reads back as it, or None when none does.

    Args:
        text: Text to write.

    Returns:
        The text without surrounding whitespace, or None when it is empty or one of
        the strings in ``_MISSING``, which import reads as an empty cell.
    """
    stripped = text.strip()
    if not stripped or stripped in _MISSING:
        return None
    return stripped


def _number_cell(value: float | None, *, minimum: float | None = None) -> str | None:
    """Returns ``value`` as a cell, or None when import would not read it back.

    Args:
        value: Number to write, or None.
        minimum: Smallest value the column's reader accepts, if it has one.

    Returns:
        The formatted number, or None for None, a non-finite value, or a value
        below ``minimum``.
    """
    if value is None or not math.isfinite(value):
        return None
    if minimum is not None and value < minimum:
        return None
    return _format_number(value)


_MessageT = TypeVar("_MessageT", bound=protobuf_message.Message)


def _find(
    repeated: Iterable[_MessageT], predicate: Callable[[_MessageT], object]
) -> _MessageT | None:
    """Returns the first element of ``repeated`` matching ``predicate``, or None."""
    return next((element for element in repeated if predicate(element)), None)


def _export_identifiers(
    reaction: reaction_pb2.Reaction,
    row: dict[str, str],
    findings: _Findings,
    label: str,
) -> None:
    """Writes rxn_id, rxn_type, and rxn_name from reaction identifiers."""
    submitted = _find(
        reaction.identifiers,
        lambda identifier: (
            identifier.type == reaction_pb2.ReactionIdentifier.CUSTOM
            and identifier.details == updates.SUBMITTED_REACTION_ID_DETAILS
            and _text_cell(identifier.value) is not None
        ),
    )
    reaction_id = _text_cell(reaction.reaction_id)
    if submitted is not None:
        row["rxn_id"] = submitted.value.strip()
        for field in ("type", "details", "value"):
            submitted.ClearField(field)
    elif reaction_id is not None:
        row["rxn_id"] = reaction_id
        reaction.ClearField("reaction_id")
    else:
        findings.add(
            "Reaction has no reaction_id or submitted ID that a SURF cell can hold; "
            "its rxn_id is empty, and SURF readers skip rows without one",
            label,
        )
    # rxn_name takes only its own identifier, so it goes first; rxn_type takes any
    # other.
    for column in ("rxn_name", "rxn_type"):
        details = _REACTION_TYPE_DETAILS[column]
        identifier = _find(
            reaction.identifiers,
            lambda identifier, column=column, details=details: (
                identifier.type == reaction_pb2.ReactionIdentifier.REACTION_TYPE
                and (column == "rxn_type" or identifier.details == details)
                and _text_cell(identifier.value) is not None
            ),
        )
        if identifier is None:
            continue
        row[column] = identifier.value.strip()
        identifier.ClearField("type")
        identifier.ClearField("value")
        # Import writes the column's own details, so other details are not restored.
        if identifier.details == details:
            identifier.ClearField("details")


def _export_provenance(reaction: reaction_pb2.Reaction, row: dict[str, str]) -> None:
    """Writes sources, the reaction date, and the record creator."""
    provenance = reaction.provenance
    metadata = provenance.reaction_metadata
    for column in ("source_type", "rxn_tech", "source_id"):
        value = _metadata_cell(metadata, column)
        if value is None:
            continue
        if column == "source_id" and _source_reading(
            value, row.get("source_type", "")
        ) != ("source_id", value):
            continue
        row[column] = value
        del metadata[column]
    for field, source_type in (
        ("doi", "publication"),
        ("patent", "patent"),
        ("publication_url", "publication"),
    ):
        value = _text_cell(getattr(provenance, field))
        if value is None or "source_id" in row:
            continue
        written_type = row.get("source_type", source_type)
        if _source_reading(value, written_type) != (field, value):
            continue
        row["source_id"] = value
        row["source_type"] = written_type
        provenance.ClearField(field)
    experiment_start = _text_cell(provenance.experiment_start.value)
    if experiment_start is not None:
        row["rxn_date"] = experiment_start
        provenance.experiment_start.ClearField("value")
    _export_record_creator(provenance.record_created, row)
    if provenance.HasField("is_mined") and not provenance.is_mined:
        provenance.ClearField("is_mined")


def _metadata_cell(
    metadata: Mapping[str, reaction_pb2.Data], column: str
) -> str | None:
    """Returns the cell for a reaction_metadata entry import would write as it."""
    if column not in metadata:
        return None
    data = metadata[column]
    if (
        data.WhichOneof("kind") != "string_value"
        or data.format
        or data.description not in ("", f"SURF {column}")
    ):
        return None
    return _text_cell(data.string_value)


def _export_record_creator(
    record: reaction_pb2.RecordEvent, row: dict[str, str]
) -> None:
    """Writes the provenance cell, clearing the creator fields it reads back as.

    Import reads a cell with an email address as a person, and any other cell as
    ``record_created.details``.

    Args:
        record: The reaction's record_created event.
        row: Row to write into.
    """
    person = record.person
    parts = [
        _text_cell(text) or ""
        for text in (person.name, person.email, person.orcid, person.organization)
    ]
    text = " ".join(part for part in parts if part)
    reading = _provenance_person(text)
    if reading is not None:
        row["provenance"] = text
        for field in ("name", "email", "orcid", "organization"):
            if getattr(reading, field) == getattr(person, field):
                person.ClearField(field)
        return
    details = _text_cell(record.details)
    if details is not None:
        row["provenance"] = details
        if _provenance_person(details) is None:
            record.ClearField("details")
    elif text:
        # Without an email address the cell reads back as details, so the creator
        # fields it holds stay in the dropped report.
        row["provenance"] = text


def _export_conditions(reaction: reaction_pb2.Reaction, row: dict[str, str]) -> None:
    """Writes temperature, atmosphere, and stirring."""
    conditions = reaction.conditions
    setpoint = conditions.temperature.setpoint
    celsius = _number_cell(_converted(setpoint, "degC"))
    if celsius is not None:
        row["temperature_deg_c"] = celsius
        _clear_value(setpoint)
    _export_vocabulary(
        conditions.pressure.atmosphere,
        "atmosphere",
        _Atmosphere.AtmosphereType.Name,
        _ATMOSPHERES,
        row,
    )
    _export_vocabulary(
        conditions.stirring,
        "stirring_shaking",
        _Stirring.StirringMethodType.Name,
        _STIRRING_METHODS,
        row,
    )


def _export_vocabulary(
    message: reaction_pb2.PressureConditions.Atmosphere
    | reaction_pb2.StirringConditions,
    column: str,
    type_name: Callable[[int], str],
    vocabulary: Mapping[str, int],
    row: dict[str, str],
) -> None:
    """Writes an atmosphere or stirring method as its type name or CUSTOM details.

    Args:
        message: Message with ``type`` and ``details`` fields.
        column: Column to write.
        type_name: Returns the name of a ``type`` value.
        vocabulary: Cell keywords import reads as each type other than CUSTOM.
        row: Row to write into.
    """
    if type_name(message.type) == "CUSTOM":
        text = _text_cell(message.details)
        if (
            text is not None
            and _keyword(text) not in vocabulary
            and _keyword(text) not in _UNSPECIFIED_TEXT
        ):
            row[column] = text
            message.ClearField("type")
            message.ClearField("details")
    elif type_name(message.type) != "UNSPECIFIED":
        row[column] = type_name(message.type)
        message.ClearField("type")


def _converted(message: ord_schema.UnitMessage, unit: str) -> float | None:
    """Returns the message's value in ``unit``, or None when it has no usable value."""
    if not message.HasField("value"):
        return None
    try:
        return _UNIT_RESOLVER.convert(message, unit).value
    except (KeyError, ValueError):
        return None


def _export_inputs(reaction: reaction_pb2.Reaction, row: dict[str, str]) -> None:
    """Writes each input component with its equivalents or solvent fraction.

    A component with no identifier SURF can hold is skipped, as import drops it.

    Args:
        reaction: Reaction whose inputs to write; the fields written are cleared.
        row: Row to write into.
    """
    counts: collections.Counter[str] = collections.Counter()
    components = []
    for key in sorted(
        reaction.inputs, key=lambda key: (reaction.inputs[key].addition_order, key)
    ):
        for component in reaction.inputs[key].components:
            prefix = _EXPORT_PREFIXES.get(component.reaction_role)
            if prefix is None:
                continue
            column = f"{prefix}_{counts[prefix] + 1}"
            if not _export_compound(component, column, row):
                continue
            counts[prefix] += 1
            component.ClearField("reaction_role")
            lot = _text_cell(component.source.lot)
            if lot is not None:
                row[f"{column}_lot"] = lot
                component.source.ClearField("lot")
            components.append((column, component))
    scale = _scale(components)
    solvent_volumes = [
        (column, liters)
        for column, component in components
        if column.startswith("solvent_")
        and (liters := _converted(component.amount.volume, "L")) is not None
        and math.isfinite(liters)
        and liters >= 0
    ]
    solvents = [column for column, _ in components if column.startswith("solvent_")]
    total_volume = sum(liters for _, liters in solvent_volumes)
    if len(solvent_volumes) != len(solvents) or total_volume <= 0:
        solvent_volumes = []
    if scale is not None:
        row["scale_mol"] = _format_number(scale)
        if solvent_volumes:
            row["concentration_mol_l"] = _format_number(scale / total_volume)
    for column, component in components:
        if column.startswith("solvent_"):
            if solvent_volumes:
                liters = dict(solvent_volumes)[column]
                row[f"{column}_fraction"] = _format_number(liters / total_volume)
                # A fraction alone gives no volume back; with scale_mol and
                # concentration_mol_l it does.
                if "concentration_mol_l" in row:
                    _clear_value(component.amount.volume)
        elif scale is not None:
            moles = _converted(component.amount.moles, "mol")
            equivalents = _number_cell(
                None if moles is None else moles / scale, minimum=0
            )
            if equivalents is not None:
                row[f"{column}_eq"] = equivalents
                _clear_value(component.amount.moles)


def _clear_value(message: ord_schema.UnitMessage) -> None:
    """Clears a value and its units, leaving any precision for the dropped report."""
    message.ClearField("value")
    message.ClearField("units")


def _scale(components: list[tuple[str, reaction_pb2.Compound]]) -> float | None:
    """Returns the moles that equivalents are relative to; see dataset_to_surf."""
    limiting = [
        moles
        for _, component in components
        if component.is_limiting
        and (moles := _converted(component.amount.moles, "mol")) is not None
    ]
    if len(limiting) == 1 and math.isfinite(limiting[0]) and limiting[0] > 0:
        return limiting[0]
    reactants = [
        moles
        for column, component in components
        if column.startswith("startingmat_")
        and (moles := _converted(component.amount.moles, "mol")) is not None
        and math.isfinite(moles)
        and moles > 0
    ]
    return min(reactants) if reactants else None


def _export_compound(
    compound: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    column: str,
    row: dict[str, str],
) -> bool:
    """Writes SMILES, InChI, CAS number, and name cells for a compound.

    Each identifier written has the fields import restores cleared. A structure held
    only as a MolBlock or CXSMILES is written as the SMILES it reads as, and the
    identifier itself stays in the dropped report.

    Args:
        compound: Input component or product to write.
        column: Column prefix, such as ``reagent_2``.
        row: Row to write into.

    Returns:
        Whether any cell was written; import drops a component without one.
    """
    written = False
    smiles = _find(
        compound.identifiers,
        lambda identifier: (
            identifier.type == _Identifier.SMILES
            and _text_cell(identifier.value) is not None
        ),
    )
    if smiles is not None:
        row[f"{column}_smiles"] = smiles.value.strip()
        smiles.ClearField("type")
        smiles.ClearField("value")
        written = True
    else:
        for identifier in message_helpers.structural_identifiers(compound):
            canonical = message_helpers.canonical_smiles_for_identifier(
                identifier.type, identifier.value
            )
            if canonical:
                row[f"{column}_smiles"] = canonical
                written = True
                break
    for field, identifier_type in (
        ("inchi", _Identifier.INCHI),
        ("cas", _Identifier.CAS_NUMBER),
        ("name", _Identifier.NAME),
        ("name", _Identifier.IUPAC_NAME),
    ):
        if f"{column}_{field}" in row:
            continue
        identifier = _find(
            compound.identifiers,
            lambda identifier, wanted=identifier_type: (
                identifier.type == wanted
                and _text_cell(identifier.value) is not None
                # Import records a CAS number with a wrong check digit as a name.
                and (wanted != _Identifier.CAS_NUMBER or _cas_number(identifier.value))
            ),
        )
        if identifier is None:
            continue
        row[f"{column}_{field}"] = identifier.value.strip()
        written = True
        identifier.ClearField("value")
        # An IUPAC name reads back as a NAME, so its type stays in the report.
        if identifier_type != _Identifier.IUPAC_NAME:
            identifier.ClearField("type")
    return written


def _export_outcome(reaction: reaction_pb2.Reaction, row: dict[str, str]) -> None:
    """Writes the first outcome's reaction time and products."""
    if not reaction.outcomes:
        return
    outcome = reaction.outcomes[0]
    hours = _number_cell(_converted(outcome.reaction_time, "h"))
    if hours is not None:
        row["time_h"] = hours
        _clear_value(outcome.reaction_time)
    # Analysis fields some written cell carries back, by analysis key. They are
    # cleared once every product is written, as products may share an analysis.
    preserved: dict[str, set[str]] = collections.defaultdict(set)
    count = 0
    for product in outcome.products:
        # A product with no identifier SURF can hold is skipped, as import drops it.
        column = f"product_{count + 1}"
        if not _export_compound(product, column, row):
            continue
        count += 1
        if product.reaction_role in (_ReactionRole.UNSPECIFIED, _ReactionRole.PRODUCT):
            product.ClearField("reaction_role")
        _export_measurements(outcome, product, column, row, preserved)
    for key, fields in preserved.items():
        for field in fields:
            outcome.analyses[key].ClearField(field)


def _export_measurements(
    outcome: reaction_pb2.ReactionOutcome,
    product: reaction_pb2.ProductCompound,
    column: str,
    row: dict[str, str],
    preserved: dict[str, set[str]],
) -> None:
    """Writes the first yield and the NMR and MS text of one product.

    Args:
        outcome: Outcome that holds ``product`` and its analyses.
        product: Product to write; the measurement fields written are cleared.
        column: Column prefix for the product, such as ``product_1``.
        row: Row to write into.
        preserved: Analysis fields a written cell carries, by analysis key; the
            caller clears them.
    """
    for measurement in list(product.measurements):
        key = measurement.analysis_key
        analysis = outcome.analyses.get(key) if key else None
        cell = ""
        percentage = (
            _number_cell(measurement.percentage.value, minimum=0)
            if measurement.percentage.HasField("value")
            else None
        )
        if (
            measurement.type == reaction_pb2.ProductMeasurement.YIELD
            and percentage is not None
            and f"{column}_yield" not in row
        ):
            row[f"{column}_yield"] = percentage
            measurement.percentage.ClearField("value")
            measurement.ClearField("type")
            if analysis is None:
                continue
            text, fields = _export_yield_type(analysis)
            if text:
                cell = f"{column}_yieldtype"
                row[cell] = text
                preserved[key] |= fields
        elif (
            measurement.type == reaction_pb2.ProductMeasurement.IDENTITY
            and analysis is not None
            and (text := _text_cell(analysis.details)) is not None
        ):
            field = (
                "nmr"
                if analysis.type in _NMR_ANALYSES
                else "ms"
                if analysis.type in _MS_ANALYSES
                else None
            )
            if field is None or f"{column}_{field}" in row:
                continue
            cell = f"{column}_{field}"
            row[cell] = text
            measurement.ClearField("type")
            preserved[key].add("details")
            if _identity_analysis_type(field, text) == analysis.type:
                preserved[key].add("type")
        if cell:
            measurement.ClearField("analysis_key")


def _export_yield_type(analysis: reaction_pb2.Analysis) -> tuple[str, set[str]]:
    """Returns the yieldtype cell for an analysis and the fields that cell carries.

    The cell is the analysis details when they read back as the same analysis, and
    otherwise a name for its type. Details that would read back as another type are
    left for the dropped report rather than written.

    Args:
        analysis: Analysis a yield measurement cites; it is not modified.

    Returns:
        The cell text, empty when no text reads back as the analysis type, and the
        analysis fields that reading the text back restores.
    """
    candidates = []
    details = _text_cell(analysis.details)
    # Import makes no analysis for "unknown" or "unspecified".
    if details is not None and details.lower() not in _UNSPECIFIED_TEXT:
        candidates.append(details)
    if analysis.type == _Analysis.WEIGHT:
        candidates.append("isolated")
    if analysis.type not in (_Analysis.UNSPECIFIED, _Analysis.CUSTOM):
        candidates.append(_Analysis.AnalysisType.Name(analysis.type))
    isolated = (
        analysis.is_of_isolated_species
        if analysis.HasField("is_of_isolated_species")
        else None
    )
    readings = {text: _yield_analysis(text) for text in candidates}
    matching = [text for text in candidates if readings[text][0] == analysis.type]
    # Prefer text that also restores is_of_isolated_species, which import sets only
    # to True.
    exact = [text for text in matching if (readings[text][1] or None) == isolated]
    if not matching:
        return "", set()
    text = (exact or matching)[0]
    fields = {"type"}
    if text == details:
        fields.add("details")
    if (readings[text][1] or None) == isolated:
        fields.add("is_of_isolated_species")
    return text, fields


def _format_number(value: float) -> str:
    """Formats a float32-derived value without its float32 rounding noise."""
    return f"{value:.6g}"


def _columns(rows: list[dict[str, str]]) -> list[str]:
    """Returns every column the rows use, plus the template's, in SURF order."""
    used = set(_TEMPLATE_COLUMNS)
    for row in rows:
        used.update(row)
    components = sorted(
        (column for column in used if _COMPONENT_COLUMN.fullmatch(column)),
        key=_component_sort_key,
    )
    return [
        *(column for column in _LEADING_COLUMNS if column in used),
        *components,
        *(column for column in _TRAILING_COLUMNS if column in used),
    ]


def _component_sort_key(column: str) -> tuple[bool, str, int, str]:
    """Orders component columns as the reference export does, with numeric indices.

    Args:
        column: A component column, such as ``solvent_2_fraction``.

    Returns:
        A key that puts inputs before products and sorts each by prefix, index, and
        field.
    """
    match = _COMPONENT_COLUMN.fullmatch(column)
    assert match is not None  # Callers pass only component columns.
    prefix, index, field = match.groups()
    return (prefix == "product", prefix, int(index), field)


def _field_paths(message: protobuf_message.Message, prefix: str = "") -> Iterator[str]:
    """Yields the path of every set scalar field in ``message``.

    Args:
        message: Message to walk.
        prefix: Path of ``message`` itself, ending in a dot, or empty at the root.

    Yields:
        Dotted field paths. Repeated elements and map entries appear under the
        field's own name, once per element.
    """
    for field, value in message.ListFields():
        path = f"{prefix}{field.name}"
        if field.message_type is None:
            yield path
        elif field.message_type.GetOptions().map_entry:
            for item in value.values():
                if isinstance(item, protobuf_message.Message):
                    yield from _field_paths(item, f"{path}.")
                else:
                    yield path
        elif message_helpers.is_repeated(field):
            for item in value:
                yield from _field_paths(item, f"{path}.")
        else:
            yield from _field_paths(value, f"{path}.")

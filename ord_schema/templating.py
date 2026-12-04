# Copyright 2020 Open Reaction Database Project Authors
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
"""Functions for enumerating a template with a spreadsheet.

A template is a pbtxt in which placeholder values begin and end with a "$" (dollar sign)
and match a unique column header in the spreadsheet. ``generate_dataset`` fills a
Reaction template once per row to build a Dataset. ``add_submessages`` fills a template
for one element of a repeated field once per row and appends the results to a single
message, e.g. one ReactionOutcome per time point of a kinetics run.

A placeholder outside quotes whose cell holds a number with units, such as "5 min" or
"25 °C", stands for the whole united message (``reaction_time: $time$``); the cell is
read with ``units.RESOLVER``.
"""

import pathlib
import re
from collections.abc import Mapping
from typing import Any, BinaryIO, TypeVar

import pandas as pd
from google.protobuf import message_factory, text_encoding, text_format

import ord_schema
from ord_schema import message_helpers, units, validations
from ord_schema.proto import dataset_pb2, reaction_pb2

_MessageT = TypeVar("_MessageT", bound=ord_schema.Message)

_PLACEHOLDER_PATTERN = re.compile(r"\$\w+\$")
# A single- or double-quoted text-format string literal, which cannot span lines.
_STRING_LITERAL_PATTERN = re.compile(r'"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)*\'')
# A cell that starts like a number: an optional sign (the resolver reads minus signs and
# dashes as hyphens), then a digit, possibly after a decimal point.
_QUANTITY_PATTERN = re.compile(r"\s*[-+\u2212\u2013\u2014]?\.?\d")


def load_spreadsheet(
    file_name_or_buffer: str | BinaryIO, suffix: str | None = None
) -> pd.DataFrame:
    """Reads a {csv, xls, xlsx} spreadsheet file.

    Args:
        file_name_or_buffer: Filename, or an open binary buffer. A buffer
            requires ``suffix``, since there is no name to read it from.
        suffix: Filename suffix, used to determine the data encoding. Anything
            other than ".xls" or ".xlsx" is read as CSV.

    Returns:
        DataFrame containing the reaction spreadsheet data.
    """
    if suffix is None:
        assert isinstance(
            file_name_or_buffer, str
        )  # Type hint; buffer requires suffix.
        suffix = pathlib.Path(file_name_or_buffer).suffix
    if suffix in [".xls", ".xlsx"]:
        return pd.read_excel(file_name_or_buffer)
    return pd.read_csv(file_name_or_buffer)


def _is_null(value: ord_schema.ScalarType) -> bool:
    """Returns whether a value is null."""
    return pd.isna(value) or (
        isinstance(value, str) and (value == "nan" or not value.strip())
    )


def _placeholder_columns(template_string: str, df: pd.DataFrame) -> pd.DataFrame:
    """Selects the columns that fill a template's placeholders, named as placeholders.

    Args:
        template_string: Pbtxt containing placeholders between dollar signs.
        df: Spreadsheet whose columns are named for the placeholders, with or
            without the dollar signs.

    Returns:
        The placeholder columns of ``df``, each renamed to its placeholder.

    Raises:
        ValueError: If there is no match for a placeholder string in df.
    """
    placeholders = set(_PLACEHOLDER_PATTERN.findall(template_string))
    for placeholder in placeholders:
        if placeholder not in df.columns:
            # Allow "$my_placeholder$" to match "my_placeholder" in df.
            if placeholder[1:-1] not in df.columns:
                raise ValueError(
                    f"Placeholder {placeholder} not found as a column in dataset "
                    "spreadsheet"
                )
            df = df.rename(columns={placeholder[1:-1]: placeholder})
    return df[list(placeholders)]


def _format_value(value: ord_schema.ScalarType, quoted: bool) -> str:
    """Returns the pbtxt that replaces a placeholder filled with ``value``.

    Args:
        value: The spreadsheet cell.
        quoted: Whether the placeholder sits inside a string literal. Outside
            one, a cell holding a number with units becomes a united message.

    Returns:
        "nan" for a null cell; the escaped text of a string cell, or the united
        message it spells; otherwise the repr of the cell.

    Raises:
        ValueError: If an unquoted string cell starts like a number but is
            neither a number nor a value with units the resolver accepts.
    """
    if pd.isna(value):
        return "nan"
    if isinstance(value, str):
        if not quoted and _QUANTITY_PATTERN.match(value) and not _is_number(value):
            try:
                message = units.RESOLVER.resolve(value)
            except (KeyError, ValueError) as error:
                raise ValueError(
                    f"cannot read {value!r} as a value with units: {error}"
                ) from error
            return f"{{ {text_format.MessageToString(message, as_one_line=True)} }}"
        return text_encoding.CEscape(value, as_utf8=False)
    return repr(value)


def _is_number(value: str) -> bool:
    """Returns whether a string parses as a float."""
    try:
        float(value)
    except ValueError:
        return False
    return True


def _substitute(string: str, substitutions: Mapping[str, ord_schema.ScalarType]) -> str:
    """Replaces each placeholder in a template with its formatted value.

    Args:
        string: Pbtxt containing placeholder substrings to replace.
        substitutions: Maps each placeholder substring to the cell that fills it.

    Returns:
        The template with every placeholder in ``substitutions`` replaced.

    Raises:
        ValueError: If a value cannot be formatted.
    """

    def replace(match: re.Match[str], quoted: bool) -> str:
        placeholder = match.group()
        if placeholder not in substitutions:
            return placeholder
        try:
            return _format_value(substitutions[placeholder], quoted=quoted)
        except ValueError as error:
            raise ValueError(f"{placeholder}: {error}") from error

    def fill(text: str, quoted: bool) -> str:
        return _PLACEHOLDER_PATTERN.sub(lambda match: replace(match, quoted), text)

    pieces = []
    position = 0
    for literal in _STRING_LITERAL_PATTERN.finditer(string):
        pieces.append(fill(string[position : literal.start()], quoted=False))
        pieces.append(fill(literal.group(), quoted=True))
        position = literal.end()
    pieces.append(fill(string[position:], quoted=False))
    return "".join(pieces)


def _has_null(substitutions: Mapping[str, ord_schema.ScalarType]) -> bool:
    """Returns whether any substituted value is null or a blank string."""
    return any(_is_null(value) for value in substitutions.values())


def _parse(string: str, message_type: type[_MessageT]) -> _MessageT:
    """Parses filled-in pbtxt, raising ValueError on failure."""
    try:
        return text_format.Parse(string, message_type())
    except text_format.ParseError as error:
        raise ValueError(
            f"Failed to parse {message_type.__name__} pbtxt after templating: {error}"
        ) from error


def _fill_template(
    string: str, substitutions: Mapping[str, ord_schema.ScalarType]
) -> reaction_pb2.Reaction:
    """Performs substring substitutions according to a dictionary.

    If any pattern has a null or blank replacement value (i.e. this is an empty
    cell in the spreadsheet), apply the following edits in the given order:

        1. If after templating, any identifier does not have a defined value,
           remove the identifier.
        2. If a compound doesn't have any identifiers, remove that compound.
        3. If a compound amount is NaN, remove that compound. An unmeasured amount
           has no value, so it is kept.
        4. If an input has no components and no crude components, remove that input.

    These edits cover *inputs* only; Compound messages elsewhere in the Reaction
    are left alone.

    Args:
        string: Reaction pbtxt containing placeholder substrings to replace.
        substitutions: Maps each placeholder substring to its replacement. A null
            or blank value triggers the pruning edits described above.

    Returns:
        Reaction message with substitutions filled in.

    Raises:
        ValueError: If a value cannot be substituted, or if the substituted
            reaction template cannot be parsed.
    """
    reaction = _parse(_substitute(string, substitutions), reaction_pb2.Reaction)
    if _has_null(substitutions):
        for message in reaction.inputs.values():
            for component in message.components:
                for identifier in list(component.identifiers):
                    if _is_null(identifier.value):
                        component.identifiers.remove(identifier)
            for component in list(message.components):
                if not component.identifiers:
                    message.components.remove(component)
                    continue
                kind = component.amount.WhichOneof("kind")
                if (
                    kind is not None
                    and kind != "unmeasured"
                    and _is_null(getattr(component.amount, kind).value)
                ):
                    message.components.remove(component)
        for key in list(reaction.inputs.keys()):
            if (
                not reaction.inputs[key].components
                and not reaction.inputs[key].crude_components
            ):
                del reaction.inputs[key]
    return reaction


def generate_dataset(
    name: str,
    description: str,
    template_string: str,
    df: pd.DataFrame,
    validate: bool = True,
) -> dataset_pb2.Dataset:
    """Generates a Dataset by enumerating a template reaction.

    Args:
        name: Dataset name.
        description: Dataset description.
        template_string: The contents of a Reaction pbtxt where placeholder
            values to be replaced are defined between dollar signs. For example,
            a SMILES identifier value could be "$product_smiles$". Placeholders
            may only use letters, numbers, and underscores.
        df: Pandas Dataframe where each row corresponds to one reaction and
            column names match placeholders in the template_string.
        validate: If True, validate each enumerated Reaction and raise on the
            first one with errors.

    Returns:
        A Dataset message.

    Raises:
        ValueError: If there is no match for a placeholder string in df.
        ValueError: If a row cannot be substituted into the template.
        ValueError: If validate is True and there are validation errors when
            validating an enumerated Reaction message.
    """
    reactions = []
    for _, substitutions in _placeholder_columns(template_string, df).iterrows():
        reaction = _fill_template(template_string, substitutions.to_dict())
        # Clear any templated reaction_id so the enumerated reactions do not
        # all share one ID.
        if reaction.reaction_id:
            reaction.ClearField("reaction_id")

        if validate:
            output = validations.validate_message(reaction, raise_on_error=False)
            if output.errors:
                raise ValueError(f"Enumerated Reaction is not valid: {output.errors}")
        reactions.append(reaction)

    return dataset_pb2.Dataset(name=name, description=description, reactions=reactions)


def _holds_null(field: ord_schema.FieldDescriptor, value: Any) -> bool:
    """Prunes one field value; returns whether a null in it remains to be removed."""
    if field.type == field.TYPE_MESSAGE:
        return _prune_nulls(value)
    return _is_null(value)


def _prune_nulls(message: ord_schema.Message, clear: bool = False) -> bool:
    """Removes each null value with the innermost repeated-field element holding it.

    A null is a NaN number or a string ``_is_null`` accepts. Map entries count
    as elements: a product measurement whose value is null goes, and the
    product stays.

    Args:
        message: The message to prune in place.
        clear: If True, a null outside every repeated field clears the field of
            ``message`` that holds it. If False, it is left for the caller.

    Returns:
        Whether a null outside every repeated field was left in place; always
        False when ``clear`` is True.
    """
    remains = False
    for field, value in message.ListFields():
        if message_helpers.is_repeated(field):
            if (
                field.message_type is not None
                and field.message_type.GetOptions().map_entry
            ):
                value_field = field.message_type.fields_by_name["value"]
                for key in list(value):
                    if _holds_null(value_field, value[key]):
                        del value[key]
            else:
                for index in reversed(range(len(value))):
                    if _holds_null(field, value[index]):
                        del value[index]
        elif _holds_null(field, value):
            if clear:
                message.ClearField(field.name)
            else:
                remains = True
    return remains


def generate_submessages(
    template_string: str, message_type: type[_MessageT], df: pd.DataFrame
) -> list[_MessageT]:
    """Fills a message template once per spreadsheet row.

    A null or blank cell removes the innermost element of a repeated field
    inside the message that holds it, such as one product measurement. One with
    no such element around it clears the top-level field that holds it, such as
    ``reaction_time``. Neither can fill an enum or a whole united message.

    Args:
        template_string: Pbtxt for one ``message_type`` message, with
            placeholders between dollar signs.
        message_type: The message class to parse each filled template as.
        df: One row per message; column names match the placeholders, with or
            without the dollar signs.

    Returns:
        The filled messages, in row order. They are not validated; validate the
        message they are added to.

    Raises:
        ValueError: If there is no match for a placeholder string in df, or if a
            row cannot be substituted into the template.
    """
    messages = []
    for index, row in _placeholder_columns(template_string, df).iterrows():
        substitutions = row.to_dict()
        try:
            message = _parse(_substitute(template_string, substitutions), message_type)
        except ValueError as error:
            raise ValueError(f"Row {index}: {error}") from error
        if _has_null(substitutions):
            _prune_nulls(message, clear=True)
        messages.append(message)
    return messages


def add_submessages(
    message: _MessageT,
    field_path: str,
    template_string: str,
    df: pd.DataFrame,
    validate: bool = True,
) -> _MessageT:
    """Appends one templated message per spreadsheet row to a repeated field.

    The within-a-message analogue of ``generate_dataset``. Typical targets on a
    Reaction:

    * ``outcomes``: a ReactionOutcome per time point of a kinetics run.
    * ``observations``: a ReactionObservation per time point.
    * ``conditions.temperature.measurements`` or
      ``conditions.pressure.measurements``: a logged temperature or pressure.

    See ``generate_submessages`` for how rows fill the template.

    Args:
        message: The message to extend, usually a Reaction. It is not modified.
        field_path: Dot-separated field names from ``message`` to a repeated
            message field, e.g. "conditions.temperature.measurements". Every
            name before the last must be a singular message field.
        template_string: Pbtxt for one element of the repeated field, with
            placeholders between dollar signs.
        df: One row per new element; column names match the placeholders, with
            or without the dollar signs.
        validate: If True, validate the extended message and raise if it has
            errors.

    Returns:
        A copy of ``message`` with the new elements appended after any already
        in the field.

    Raises:
        ValueError: If field_path does not name a repeated message field.
        ValueError: If there is no match for a placeholder string in df, or if a
            row cannot be substituted into the template.
        ValueError: If validate is True and the extended message has validation
            errors.
    """
    extended = type(message)()
    extended.CopyFrom(message)
    container, element_type = _repeated_field(extended, field_path)
    container.extend(generate_submessages(template_string, element_type, df))
    if validate:
        output = validations.validate_message(extended, raise_on_error=False)
        if output.errors:
            raise ValueError(
                f"{type(message).__name__} with templated {field_path} is not valid: "
                f"{output.errors}"
            )
    return extended


def _repeated_field(
    message: ord_schema.Message, field_path: str
) -> tuple[Any, type[ord_schema.Message]]:
    """Finds the repeated message field that a dot-separated path names.

    Args:
        message: The message the path starts from.
        field_path: Dot-separated field names; every name before the last must
            be a singular message field, and the last a repeated message field
            other than a map.

    Returns:
        The repeated field's container within ``message``, and the class of its
        elements.

    Raises:
        ValueError: If a name along the path is missing or of the wrong kind.
    """
    *parents, name = field_path.split(".")
    for parent in parents:
        _message_field(message, parent, repeated=False)
        message = getattr(message, parent)
    field = _message_field(message, name, repeated=True)
    return getattr(message, name), message_factory.GetMessageClass(field.message_type)


def _message_field(
    message: ord_schema.Message, name: str, repeated: bool
) -> ord_schema.FieldDescriptor:
    """Looks up a message-typed field, other than a map, by name.

    Args:
        message: The message that holds the field.
        name: The field name.
        repeated: Whether the field must be repeated rather than singular.

    Returns:
        The field's descriptor.

    Raises:
        ValueError: If ``message`` has no such field of the requested kind.
    """
    descriptor = message.DESCRIPTOR
    assert descriptor is not None  # Type hint.
    field = descriptor.fields_by_name.get(name)
    if (
        field is None
        or field.message_type is None
        or field.message_type.GetOptions().map_entry
        or message_helpers.is_repeated(field) != repeated
    ):
        kind = "repeated" if repeated else "singular"
        raise ValueError(
            f"{name!r} is not a {kind} message field of {descriptor.full_name}"
        )
    return field

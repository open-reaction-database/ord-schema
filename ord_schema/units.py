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
"""Helpers for translating strings with units."""

import logging
import re
from typing import TypeAlias

import numpy as np

import ord_schema
from ord_schema.proto import reaction_pb2

logger = logging.getLogger(__name__)

# Protobuf-generated enum constants (e.g. reaction_pb2.Time.DAY) are int-valued;
# there is no public google.protobuf type for “any enum member” in Python.
ProtoEnumMember: TypeAlias = int

# Accepted synonyms for units. Both these entries and the string being resolved are
# lowercased before matching, so the casing below is decorative.
_UNIT_SYNONYMS: dict[type[ord_schema.UnitMessage], dict[ProtoEnumMember, list[str]]] = {
    reaction_pb2.Time: {
        reaction_pb2.Time.DAY: ["d", "day", "days"],
        reaction_pb2.Time.HOUR: ["h", "hour", "hours", "hr", "hrs"],
        reaction_pb2.Time.MINUTE: ["min", "mins", "minute", "minutes"],
        reaction_pb2.Time.SECOND: ["s", "sec", "secs", "second", "seconds"],
    },
    reaction_pb2.Mass: {
        reaction_pb2.Mass.GRAM: ["g", "gram", "grams", "gs", "gm", "gms", "gr"],
        reaction_pb2.Mass.MILLIGRAM: ["mg", "mgs", "milligrams", "milligram"],
        reaction_pb2.Mass.MICROGRAM: [
            "μg",
            "µg",
            "ug",
            "ugs",
            "micg",
            "micgs",
            "micrograms",
            "microgram",
        ],
        reaction_pb2.Mass.KILOGRAM: ["kg", "kgs", "kilogram", "kilograms"],
    },
    reaction_pb2.Moles: {
        reaction_pb2.Moles.MOLE: ["mol", "mols", "mole", "moles"],
        reaction_pb2.Moles.MILLIMOLE: [
            "mmol",
            "millimol",
            "millimole",
            "millimoles",
            "mmols",
            "mmole",
            "mmoles",
        ],
        reaction_pb2.Moles.MICROMOLE: [
            "μmol",
            "µmol",
            "umol",
            "umols",
            "micromole",
            "micromoles",
        ],
        reaction_pb2.Moles.NANOMOLE: ["nmol", "nanomole", "nanomoles"],
    },
    reaction_pb2.Volume: {
        reaction_pb2.Volume.MILLILITER: [
            "mL",
            "milliliter",
            "milliliters",
            "millilitre",
            "millilitres",
            "cc",
            "cm3",
            "cm^3",
            "mls",
        ],
        reaction_pb2.Volume.MICROLITER: [
            "μL",
            "µL",
            "uL",
            "micl",
            "microliter",
            "microliters",
        ],
        reaction_pb2.Volume.LITER: ["L", "liter", "liters", "litre", "litres"],
        reaction_pb2.Volume.NANOLITER: ["nL", "nanoliter", "nanoliters"],
    },
    reaction_pb2.Length: {
        reaction_pb2.Length.CENTIMETER: ["cm", "centimeter"],
        reaction_pb2.Length.MILLIMETER: ["millimeter", "millimeters"],
        reaction_pb2.Length.METER: ["meter", "meters"],
        reaction_pb2.Length.INCH: ["in", "inch", "inches"],
        reaction_pb2.Length.FOOT: ["ft", "foot", "feet"],
    },
    reaction_pb2.Pressure: {
        reaction_pb2.Pressure.BAR: ["bar", "barg", "bars"],
        reaction_pb2.Pressure.ATMOSPHERE: ["atm", "atmosphere", "atmospheres"],
        reaction_pb2.Pressure.PSI: ["psi"],
        reaction_pb2.Pressure.KPSI: ["kpsi"],
        reaction_pb2.Pressure.PASCAL: ["Pa", "pascal", "pascals", "pas"],
        reaction_pb2.Pressure.KILOPASCAL: ["kPa", "kilopascals", "kPas"],
        reaction_pb2.Pressure.TORR: ["torr"],
        reaction_pb2.Pressure.MM_HG: ["mmHg", "mm Hg"],
    },
    reaction_pb2.Temperature: {
        reaction_pb2.Temperature.CELSIUS: [
            "°C",
            "C",
            "degC",
            "°celsius",
            "celsius",
            "degrees C",
        ],
        reaction_pb2.Temperature.FAHRENHEIT: ["°F", "F", "degF", "fahrenheit"],
        reaction_pb2.Temperature.KELVIN: ["K", "degK", "Kelvin"],
    },
    reaction_pb2.Current: {
        reaction_pb2.Current.AMPERE: ["A", "ampere", "amps", "amp"],
        reaction_pb2.Current.MILLIAMPERE: [
            "mA",
            "milliampere",
            "milliamp",
            "milliamps",
        ],
    },
    reaction_pb2.Voltage: {
        reaction_pb2.Voltage.VOLT: ["V", "volt", "volts"],
        reaction_pb2.Voltage.MILLIVOLT: ["mV", "millivolt", "millivolts"],
    },
    reaction_pb2.Wavelength: {
        reaction_pb2.Wavelength.NANOMETER: ["nm", "nanometer", "nanometers"],
        reaction_pb2.Wavelength.WAVENUMBER: [
            "cm⁻¹",
            "cm^-1",
            "cm-1",
            "wavenumber",
            "1/cm",
        ],
    },
    reaction_pb2.FlowRate: {
        reaction_pb2.FlowRate.MICROLITER_PER_MINUTE: ["μL/min", "µL/min", "uL/min"],
        reaction_pb2.FlowRate.MICROLITER_PER_SECOND: ["μL/s", "µL/s", "uL/s"],
        reaction_pb2.FlowRate.MILLILITER_PER_MINUTE: ["mL/min"],
        reaction_pb2.FlowRate.MILLILITER_PER_SECOND: ["mL/s"],
        reaction_pb2.FlowRate.MICROLITER_PER_HOUR: ["μL/h", "µL/h", "uL/h"],
    },
    reaction_pb2.Force: {
        reaction_pb2.Force.NEWTON: ["N", "newton", "newtons"],
        reaction_pb2.Force.MILLINEWTON: ["mN", "millinewton", "millinewtons"],
    },
    reaction_pb2.Frequency: {
        reaction_pb2.Frequency.HERTZ: ["Hz", "hertz"],
        reaction_pb2.Frequency.RPM: ["rpm", "rev/min", "revolutions/minute"],
    },
    # "g" is the gram, so standard gravity takes its subscripted symbols; "gE" is
    # CMCCDB's spelling.
    reaction_pb2.GravitationalAcceleration: {
        reaction_pb2.GravitationalAcceleration.STANDARD_GRAVITATIONAL_ACCELERATION: [
            "g0",
            "gn",
            "gE",
        ],
    },
}

_FORBIDDEN_UNITS = {
    "m": "ambiguous between meter and minute",
}

# Typeset text, and text extracted from PDFs, often has a minus sign (U+2212), an en
# dash (U+2013), or an em dash (U+2014) where a hyphen is meant. The resolver's pattern
# matches none of them, so reading each as a hyphen only admits strings the pattern
# would otherwise reject.
_HYPHEN_TRANSLATION = str.maketrans(dict.fromkeys("\u2212\u2013\u2014", "-"))

# Temperature conversions to and from Celsius, used as an intermediate when
# converting between temperature units.
_TO_CELSIUS = {
    reaction_pb2.Temperature.CELSIUS: lambda T: T,
    reaction_pb2.Temperature.FAHRENHEIT: lambda T: (T - 32) * 5 / 9,
    reaction_pb2.Temperature.KELVIN: lambda T: T - 273.15,
}
_FROM_CELSIUS = {
    reaction_pb2.Temperature.CELSIUS: lambda T: T,
    reaction_pb2.Temperature.FAHRENHEIT: lambda T: T * 9 / 5 + 32,
    reaction_pb2.Temperature.KELVIN: lambda T: T + 273.15,
}

# Conversion factor between wavenumber (cm⁻¹) and wavelength (nm): nm·cm⁻¹.
_WAVENUMBER_NM_CM = 1e7

_UNIT_CONVERSIONS: dict[
    type[ord_schema.UnitMessage], dict[ProtoEnumMember, int | float]
] = {
    # Concentration spellings live in CONCENTRATION_UNIT_SYNONYMS because "M" and
    # "molar" collide with mass and mole spellings, but conversion is keyed by message
    # type, so there is nothing to keep apart here.
    reaction_pb2.Concentration: {
        reaction_pb2.Concentration.MOLAR: 1,
        reaction_pb2.Concentration.MILLIMOLAR: 0.001,
        reaction_pb2.Concentration.MICROMOLAR: 0.000001,
    },
    reaction_pb2.Time: {
        reaction_pb2.Time.DAY: 24,
        reaction_pb2.Time.HOUR: 1,
        reaction_pb2.Time.MINUTE: 1 / 60,
        reaction_pb2.Time.SECOND: 1 / 3600,
    },
    reaction_pb2.Mass: {
        reaction_pb2.Mass.GRAM: 1000,
        reaction_pb2.Mass.MILLIGRAM: 1,
        reaction_pb2.Mass.MICROGRAM: 0.001,
        reaction_pb2.Mass.KILOGRAM: 1000000,
    },
    reaction_pb2.Moles: {
        reaction_pb2.Moles.MOLE: 1000,
        reaction_pb2.Moles.MILLIMOLE: 1,
        reaction_pb2.Moles.MICROMOLE: 0.001,
        reaction_pb2.Moles.NANOMOLE: 0.000001,
    },
    reaction_pb2.Volume: {
        reaction_pb2.Volume.MILLILITER: 1,
        reaction_pb2.Volume.MICROLITER: 0.001,
        reaction_pb2.Volume.LITER: 1000,
        reaction_pb2.Volume.NANOLITER: 0.000001,
    },
    reaction_pb2.Length: {
        reaction_pb2.Length.CENTIMETER: 1,
        reaction_pb2.Length.MILLIMETER: 0.1,
        reaction_pb2.Length.METER: 100,
        reaction_pb2.Length.INCH: 2.54,
        reaction_pb2.Length.FOOT: 30.48,
    },
    reaction_pb2.Pressure: {
        reaction_pb2.Pressure.BAR: 1 / 1.01325,
        reaction_pb2.Pressure.ATMOSPHERE: 1,
        reaction_pb2.Pressure.PSI: 1 / 14.69595,
        reaction_pb2.Pressure.KPSI: 1000 / 14.69595,
        reaction_pb2.Pressure.PASCAL: 1 / 101325,
        reaction_pb2.Pressure.KILOPASCAL: 1000 / 101325,
        # Torr and mmHg differ by ~2e-7 relative (mmHg is defined from the density of
        # mercury, torr as exactly 1/760 atm); the schema keeps them as separate units
        # because sources report both, and 1/760 is correct for either at any precision
        # reaction data carries.
        reaction_pb2.Pressure.TORR: 1 / 760,
        reaction_pb2.Pressure.MM_HG: 1 / 760,
    },
    reaction_pb2.Current: {
        reaction_pb2.Current.AMPERE: 1,
        reaction_pb2.Current.MILLIAMPERE: 0.001,
    },
    reaction_pb2.Voltage: {
        reaction_pb2.Voltage.VOLT: 1,
        reaction_pb2.Voltage.MILLIVOLT: 0.001,
    },
    reaction_pb2.FlowRate: {
        reaction_pb2.FlowRate.MICROLITER_PER_MINUTE: 1,
        reaction_pb2.FlowRate.MICROLITER_PER_SECOND: 60,
        reaction_pb2.FlowRate.MILLILITER_PER_MINUTE: 1000,
        reaction_pb2.FlowRate.MILLILITER_PER_SECOND: 60000,
        reaction_pb2.FlowRate.MICROLITER_PER_HOUR: 1 / 60,
    },
    reaction_pb2.Force: {
        reaction_pb2.Force.NEWTON: 1,
        reaction_pb2.Force.MILLINEWTON: 0.001,
    },
    reaction_pb2.Frequency: {
        reaction_pb2.Frequency.HERTZ: 1,
        reaction_pb2.Frequency.RPM: 1 / 60,
    },
    reaction_pb2.GravitationalAcceleration: {
        reaction_pb2.GravitationalAcceleration.STANDARD_GRAVITATIONAL_ACCELERATION: 1,
    },
}

# Concentration units are defined separately since they are not needed for any
# native fields in the reaction schema.
CONCENTRATION_UNIT_SYNONYMS: dict[
    type[ord_schema.UnitMessage], dict[ProtoEnumMember, list[str]]
] = {
    reaction_pb2.Concentration: {
        reaction_pb2.Concentration.MOLAR: ["M", "molar"],
        reaction_pb2.Concentration.MILLIMOLAR: ["mM", "millimolar"],
        reaction_pb2.Concentration.MICROMOLAR: ["uM", "micromolar"],
    },
}

CONCENTRATION_M_PER_UNIT: dict[ProtoEnumMember, float] = {
    reaction_pb2.Concentration.ConcentrationUnit.MOLAR: 1,
    reaction_pb2.Concentration.ConcentrationUnit.MILLIMOLAR: 1e-3,
    reaction_pb2.Concentration.ConcentrationUnit.MICROMOLAR: 1e-6,
}


class UnitResolver:
    """Resolver class for translating value+unit strings into messages."""

    def __init__(
        self,
        unit_synonyms: dict[
            type[ord_schema.UnitMessage], dict[ProtoEnumMember, list[str]]
        ]
        | None = None,
        forbidden_units: dict[str, str] | None = None,
    ) -> None:
        """Initializes a UnitResolver.

        Args:
            unit_synonyms: Maps message type, then unit enum member, to the
                strings that spell that unit. Entries are lowercased while the
                lookup table is built, and two units may not claim the same
                spelling. Defaults to ``_UNIT_SYNONYMS``.
            forbidden_units: Maps a plausible spelling to the reason it cannot
                be resolved; the prototypical case is ambiguity (e.g. "m" can
                mean meter or minute). Defaults to ``_FORBIDDEN_UNITS``; pass an
                empty dictionary to forbid nothing.
        """
        if unit_synonyms is None:
            unit_synonyms = _UNIT_SYNONYMS
        if forbidden_units is None:
            forbidden_units = _FORBIDDEN_UNITS
        self._forbidden_units = forbidden_units
        self._resolver = {}
        for message in unit_synonyms:
            for unit in unit_synonyms[message]:
                for raw_unit in unit_synonyms[message][unit]:
                    string_unit = raw_unit.lower()
                    if string_unit in self._resolver:
                        raise KeyError(f"duplicated unit: {string_unit}")
                    self._resolver[string_unit] = (message, unit)
        # Values must have zero or one decimal point, which may lead (".5"), and
        # may carry an exponent with or without a sign ("1e07", "1e-05", and
        # "1e+07", which is how format_message writes large values). Whitespace
        # between the value and the unit is optional. Units may contain "/", "^",
        # and "⁻" ("mL/min", "1/cm", "cm^-1", "cm⁻¹") and may end in "-1"
        # ("cm-1"). Other hyphens are permitted only in the numeric part, as in
        # "1-2 h".
        number = r"-?(?:\d+\.?\d*|\.\d+)"
        self._pattern = re.compile(
            rf"({number}(?:[eE][+-]?\d+)?)(?:[-±]({number}))?"
            r"\s*([\w\sμ°/^⁻]+(?:-1)?)\.?"
        )

    def resolve(self, string: str, allow_range: bool = False) -> ord_schema.UnitMessage:
        """Resolves a string into a message containing a value with units.

        Args:
            string: The string to parse; must contain a numeric value and a
                string unit. For example: "1.25 h". Minus signs, en dashes, and
                em dashes read as hyphens.
            allow_range: If True, ranges like "1-2 h" can be provided and the
                average value will be reported along with the standard
                deviation.

        Returns:
            Message containing a numeric value with units listed in the schema.

        Raises:
            ValueError: if string does not contain a value with units, or if
                the value is invalid.
            KeyError: if the unit is unrecognized or forbidden.
        """
        # NOTE(kearnes): Use fullmatch() to catch cases with multiple matches.
        match = self._pattern.fullmatch(string.strip().translate(_HYPHEN_TRANSLATION))
        if not match:
            raise ValueError(f"string does not contain a value with units: {string}")
        value, range_value, string_unit = match.groups()
        precision = None
        if range_value is not None:
            if "±" in string:
                value = float(value)
                precision = float(range_value)
            elif not allow_range:
                raise ValueError(
                    f"string appears to contain a range of values but allow_range "
                    f"is False: {string}"
                )
            else:
                values = np.asarray([value, range_value], dtype=float)
                value = values.mean()
                precision = values.std()
        else:
            value = float(value)
        assert string_unit is not None  # Type hint.
        message_cls, unit = self.resolve_unit(string_unit)
        if value < 0.0 and message_cls != reaction_pb2.Temperature:
            raise ValueError(
                f"negative values are only allowed for temperature: {string}"
            )
        if precision:
            return message_cls(value=value, precision=precision, units=unit)
        return message_cls(value=value, units=unit)

    def resolve_unit(
        self, string_unit: str
    ) -> tuple[type[ord_schema.UnitMessage], ProtoEnumMember]:
        """Resolves a unit string into its message type and unit ENUM value.

        Args:
            string_unit: The string unit to parse; for example: "gram".

        Returns:
            Tuple containing the message type and unit ENUM value.

        Raises:
            KeyError: if string unit cannot be parsed.
        """
        string_unit = string_unit.lower()
        if string_unit in self._forbidden_units:
            raise KeyError(
                f"forbidden units: {string_unit}: "
                f"({self._forbidden_units[string_unit]})"
            )
        if string_unit not in self._resolver:
            raise KeyError(f"unrecognized units: {string_unit}")
        message_cls, unit = self._resolver[string_unit]
        return (message_cls, unit)

    def convert(
        self, message: ord_schema.UnitMessage, new_units: str | int
    ) -> ord_schema.UnitMessage:
        """Converts a united message into another of the same type with different units.

        Args:
            message: a message with units, e.g., Mass, Length.
            new_units: the desired units of the new message, expressed
                either as a string or an integer (ENUM value). Use of a
                string is recommended due to the ambiguity of using
                ENUM values; for example, Mass.GRAM == Time.MINUTE.

        Returns:
            A new message with units, e.g., Mass, Length.

        Raises:
            KeyError: If the resolver rejects the unit string or either unit value
                does not identify a supported unit for the message type.
            ValueError: If the unit string names a unit for a different message type.
        """
        message_type = type(message)
        if isinstance(new_units, str):
            new_message_type, new_units = self.resolve_unit(new_units)
            if new_message_type != message_type:
                raise ValueError(
                    "Cannot convert units between messages of different types"
                )
        new_message = message_type(units=new_units)

        if message_type == reaction_pb2.Temperature:
            temperature_celsius = _TO_CELSIUS[message.units](message.value)
            new_message.value = _FROM_CELSIUS[new_units](temperature_celsius)
            if message.precision:
                if (
                    message.units == reaction_pb2.Temperature.FAHRENHEIT
                    and new_units
                    in (
                        reaction_pb2.Temperature.CELSIUS,
                        reaction_pb2.Temperature.KELVIN,
                    )
                ):
                    new_message.precision = message.precision * 5 / 9
                elif (
                    message.units
                    in (
                        reaction_pb2.Temperature.CELSIUS,
                        reaction_pb2.Temperature.KELVIN,
                    )
                    and new_units == reaction_pb2.Temperature.FAHRENHEIT
                ):
                    new_message.precision = message.precision * 9 / 5
                else:
                    new_message.precision = message.precision

        elif message_type == reaction_pb2.Wavelength:
            wavelength_units = _UNIT_SYNONYMS[reaction_pb2.Wavelength]
            if message.units not in wavelength_units:
                raise KeyError(message.units)
            if new_units not in wavelength_units:
                raise KeyError(new_units)
            if message.units != new_units:
                new_message.value = _WAVENUMBER_NM_CM / message.value
                # Inverting maps the interval [value - precision, value + precision]
                # onto an asymmetric one, so the converted precision is half its width.
                # An interval reaching or crossing zero inverts to an unbounded one,
                # which no precision describes -- the value still converts, so it is
                # kept and the precision left unset rather than failing the conversion.
                if message.precision and message.value > message.precision:
                    new_message.precision = (
                        _WAVENUMBER_NM_CM
                        / 2
                        * (
                            1 / (message.value - message.precision)
                            - 1 / (message.value + message.precision)
                        )
                    )
            else:
                new_message.value = message.value
                if message.precision:
                    new_message.precision = message.precision

        else:
            # All other cases can be handled by a multiplier conversion.
            new_message.value = (
                message.value
                * _UNIT_CONVERSIONS[message_type][message.units]
                / _UNIT_CONVERSIONS[message_type][new_units]
            )
            if message.precision:
                new_message.precision = (
                    message.precision
                    * _UNIT_CONVERSIONS[message_type][message.units]
                    / _UNIT_CONVERSIONS[message_type][new_units]
                )
        return new_message


# Shared default, so callers using the standard synonyms do not each build one.
# Custom synonyms need their own UnitResolver.
RESOLVER = UnitResolver()


def canonical_value(message: ord_schema.UnitMessage, target: str) -> float | None:
    """Converts a united message to ``target`` units, or returns None if it cannot.

    Null beats raising for a derived column: the column is named for ``target``, so an
    unconverted value has nowhere to say it is in different units, and a number there
    would be read as ``target``.

    Args:
        message: A united message, e.g. Temperature or Mass.
        target: Unit to convert to, spelled as the resolver understands it, e.g. "K".

    Returns:
        The converted value, or None when the message records no value, records no
        units, or records units that cannot be converted to ``target``. A wavenumber of
        zero is in the last group: converting it to a wavelength divides by it.
    """
    if not message.HasField("value") or not message.units:
        return None
    try:
        return RESOLVER.convert(message, target).value
    except (KeyError, ValueError, ZeroDivisionError):
        logger.warning(
            "cannot convert %s to %s; reading as null",
            type(message).__name__,
            target,
        )
        return None


def canonical_precision(message: ord_schema.UnitMessage, target: str) -> float | None:
    """Converts a united message's precision to ``target`` units, or returns None.

    Precision is recorded in the same units as the value, so it converts with the value
    and is null wherever the value is -- a column named for ``target`` has nowhere to
    say its uncertainty is in different units, and an uncertainty published beside a
    null reads as a measurement nobody took but everybody bounded.

    Args:
        message: A united message, e.g. Temperature or Mass.
        target: Unit to convert to, spelled as the resolver understands it, e.g. "K".

    Returns:
        The converted precision, or None when the message records no precision, no
        value to attach it to, no units, or units that cannot be converted to
        ``target``. Also None where the conversion declines to state one: an inverted
        interval reaching or crossing zero is unbounded, and no number describes it.
    """
    if not message.HasField("value") or not message.units:
        return None
    try:
        # Read from the conversion rather than scaling here: Temperature is an offset
        # scale, where precision converts by the ratio alone, and Wavelength inverts,
        # where it does not converge on a single factor at all. Presence follows the
        # conversion for the same reason -- it is what knows whether the target units
        # can carry an uncertainty at all.
        converted = RESOLVER.convert(message, target)
        return converted.precision if converted.HasField("precision") else None
    except (KeyError, ValueError, ZeroDivisionError):
        logger.warning(
            "cannot convert %s precision to %s; reading as null",
            type(message).__name__,
            target,
        )
        return None


def format_message(message: ord_schema.UnitMessage) -> str | None:
    """Formats a united message into a string.

    Args:
        message: a message with units, e.g., Mass, Length.

    Returns:
        A string describing the value, e.g., "5.0 (± 0.1) mL" using the
            first unit synonym listed for that unit.
    """
    message_type = type(message)
    if message.units == message_type().UNSPECIFIED:
        return None
    synonyms = (
        CONCENTRATION_UNIT_SYNONYMS
        if message_type in CONCENTRATION_UNIT_SYNONYMS
        else _UNIT_SYNONYMS
    )
    txt = f"{message.value:.7g} "
    if message.precision:
        txt += f"(± {message.precision:.7g}) "
    txt += synonyms[message_type][message.units][0]
    return txt


def compute_solute_quantity(
    volume: reaction_pb2.Volume, concentration: reaction_pb2.Concentration
) -> reaction_pb2.Amount:
    """Computes the quantity of a solute, given volume and concentration."""
    volume_conversion = _UNIT_CONVERSIONS[reaction_pb2.Volume][volume.units]
    volume_liter = volume.value * volume_conversion / 1000
    concentration_conversion = CONCENTRATION_M_PER_UNIT[concentration.units]
    concentration_molar = concentration.value * concentration_conversion

    moles = volume_liter * concentration_molar
    if moles < 1e-6:
        value = moles * 1e9
        unit = reaction_pb2.Moles.NANOMOLE
    elif moles < 1e-3:
        value = moles * 1e6
        unit = reaction_pb2.Moles.MICROMOLE
    elif moles < 1:
        value = moles * 1e3
        unit = reaction_pb2.Moles.MILLIMOLE
    else:
        value = moles
        unit = reaction_pb2.Moles.MOLE
    return reaction_pb2.Amount(moles=reaction_pb2.Moles(value=value, units=unit))

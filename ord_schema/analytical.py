# Copyright 2026 Open Reaction Database Project Authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Reads analytical characterization text into structured messages.

The text is the characterization data a journal's supporting information prints, such
as::

    1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.0 Hz, 2H), 3.85 (s, 3H).

``parse_nmr`` reads one NMR spectrum into an ``NmrSpectrum``, and ``parse_nmr_spectra``
reads every spectrum in a paragraph that lists several. ``nmr_analysis`` wraps a
spectrum in the ``Analysis`` that holds it.

**Nothing is dropped silently.** Each result keeps the text it was given, and each span
the parser could not read comes back as a ``ParseIssue`` carrying its offsets into that
text. A result with no issues accounts for every character of its input.

What the header's parentheses hold is told apart by shape: a frequency (``400 MHz``), a
temperature (``298 K``), a decoupled nucleus (``1H-decoupled``), and a solvent, which
is recognized by its spelling (``CDCl3``, ``DMSO-d6``, ``Chloroform-d``). A peak's
parentheses hold a multiplicity code, couplings (``J = 8.0, 2.0 Hz``, ``J 8.0``,
``3JHH = 7.1 Hz``) and an integration (``2H``, ``2C``) in any order; anything else there
is kept as the peak's assignment, notes such as "minor rotamer" included. An item that
looks like a coupling or a number but does not read as one is reported rather than kept,
as is an integration counting an element other than the observed one.

Strings copied into the messages (the solvent, coupling labels, assignments) carry ASCII
digits, hyphens and primes in place of the superscripts, subscripts, dashes and primes
a copy from a PDF holds, so "DMSO-d₆" is stored as "DMSO-d6". ``NmrSpectrum.text`` keeps
the original.

A peak list ends at the first item that does not start with a chemical shift, and the
rest of the text is reported, so the IR and HRMS data that follow NMR data in a
paragraph are never read as peaks. Those techniques have no message yet; each would get
a field on ``Analysis`` beside ``nmr_spectrum`` and a parser here returning a result of
the same shape.
"""

import dataclasses
import re

from ord_schema.proto import reaction_pb2

# Each replacement is one character, so an offset into the translated text is an offset
# into the original.
_TRANSLATION = str.maketrans(
    {
        **{
            superscript: str(digit)
            for digit, superscript in enumerate(
                "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079"
            )
        },
        **{
            subscript: str(digit)
            for digit, subscript in enumerate(
                "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089"
            )
        },
        # Hyphens, dashes, and the minus sign. Ranges and negative shifts are told
        # apart by position, since journals use each of these for both.
        **dict.fromkeys("\u2010\u2011\u2012\u2013\u2014\u2015\u2212\ufe63\uff0d", "-"),
        **dict.fromkeys("\u00a0\u2002\u2003\u2007\u2009\u200a\u200b\u202f", " "),
        **dict.fromkeys("\u2019\u02b9\u2032", "'"),
        # Mathematical italic and bold small deltas.
        **dict.fromkeys("\U0001d6c5\U0001d6ff\U0001d739\U0001d773\U0001d7ad", "\u03b4"),
        "\U0001d43d": "J",  # Mathematical italic capital J.
        "\u00ba": "\u00b0",  # Masculine ordinal, often typed for a degree sign.
    }
)

_NUMBER = r"-?\d+(?:\.\d+)?"

# The start of a spectrum: "1H NMR", "13C{1H} NMR", "1H-NMR", or the "δH" that opens a
# spectrum in the RSC style.
_HEADER_START = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    r"(?P<nucleus>\d{1,3}[A-Z][a-z]?)"
    r"(?P<decoupling>(?:\s?-?\s?\{[^{}]*\})*)"
    r"\s?-?\s?(?i:nmr)\b"
    r"|δ(?P<element>Si|H|C|F|P|B|N)(?![A-Za-z])"
    r")"
)
_ELEMENT_NUCLEI = {
    "H": "1H",
    "C": "13C",
    "F": "19F",
    "P": "31P",
    "B": "11B",
    "N": "15N",
    "Si": "29Si",
}
_NUCLEUS = re.compile(r"\d{1,3}[A-Z][a-z]?")
_BRACES = re.compile(r"\{([^{}]*)\}")
_OPEN_CONDITIONS = re.compile(r"\s*:?\s*\(")
_IN_SOLVENT = re.compile(r"\s*,?\s*in\s+(?P<solvent>[^\s,;:δ]+)")
_DELTA = re.compile(
    r"\s*[:,]?\s*(?:(?:δ|(?i:delta))(?:[A-Z][a-z]?)?\s*)?"
    r"(?:\(\s*(?i:ppm)\s*\)|(?i:ppm)\b)?\s*[:=]?\s*"
)

_FREQUENCY = re.compile(r"(?:at\s+)?(?P<value>\d+(?:\.\d+)?)\s*(?i:mhz)")
_TEMPERATURE = re.compile(
    r"(?:(?:T\s*=|at)\s*)?(?P<value>" + _NUMBER + r")\s*(?P<units>K|°\s*C|oC|℃)"
)
_DECOUPLED = re.compile(r"(?P<nucleus>\d{1,3}[A-Z][a-z]?)[- ](?i:decoupled)")
_SOLVENT = re.compile(
    r"(?i:deuter|chloroform|dmso|methanol|acetone|benzene|toluene|pyridine|"
    r"acetonitrile|nitromethane|dichloromethane|methylene|tetrahydrofuran|thf|water)"
    r"|CD|D2O|C\d+D\d+|MeOD|-d\d*\b|\bd\d+-|CCl4|CS2|TFA"
)

_SHIFT = re.compile(
    r"(?P<first>" + _NUMBER + r")(?:\s*(?:-|to)\s*(?P<second>" + _NUMBER + r"))?"
)
_AFTER_PEAK = re.compile(r"\s*(?:(?i:ppm)\b)?\s*\.?\s*")
_AND = re.compile(r"(?:and|&)\s+")

# A coupling value: a number that is not the count of an integration such as "2H".
_COUPLING_VALUE = r"\d+(?:\.\d+)?(?![\d.])(?!\s*(?!Hz\b|and\b)[A-Za-z])"
_COUPLING = re.compile(
    r"(?<![A-Za-z0-9])"
    r"(?P<label>\d?J(?:\s?\(\s?[A-Z][a-z]?\s?,\s?[A-Z][a-z]?\s?\)"
    r"|[A-Z][a-z]?(?:-?[A-Z][a-z]?)?|\d)?)"
    r"\s*[=:]?\s*"
    r"(?P<values>"
    + _COUPLING_VALUE
    + r"(?:\s*(?:Hz)?\s*(?:,|and|&)\s*"
    + _COUPLING_VALUE
    + r")*)"
    r"(?:\s*Hz\b)?"
)
_LOOKS_LIKE_COUPLING = re.compile(r"(?<![A-Za-z])J(?![a-z])|Hz\b")
_INTEGRATION = re.compile(
    r"(?P<count>\d+(?:\.\d+)?)\s*(?:[x×]\s*)?(?P<element>[A-Z][a-z]?)"
    r"|[x×]\s*(?P<times>\d+)"
)
_BARE_NUMBER = re.compile(_NUMBER)

_MULTIPLICITY_PREFIX = re.compile(r"(?P<word>broad|br\.?|apparent|app\.?|pseudo-?)\s*")
_MULTIPLICITY_SUFFIX = re.compile(
    r"\s*(?:\(\s*(?:br\.?|broad)\s*\)|\s(?:br\.?|broad))$"
)
_MULTIPLICITY_BASE = re.compile(r"s|m|(?:[dtqp]|sext|sept)+m?")
_MULTIPLICITY_WORDS = {
    "singlet": "s",
    "doublet": "d",
    "triplet": "t",
    "quartet": "q",
    "quintet": "p",
    "pentet": "p",
    "sextet": "sext",
    "septet": "sept",
    "heptet": "sept",
    "multiplet": "m",
    "quint": "p",
    "quin": "p",
    "qui": "p",
    "qn": "p",
    "pent": "p",
    "sex": "sext",
    "sxt": "sext",
    "hex": "sext",
    "sep": "sept",
    "spt": "sept",
    "hept": "sept",
    "mult": "m",
}
_SPIN_SYSTEM = re.compile(
    r"(?P<letters>A{1,2}'*(?:[BMX]{1,2}'*){1,2})"
    r"(?:\s*(?P<quartet>q|quartet))?(?:\s+system)?"
)

_NMR_ANALYSIS_TYPES = {
    "1H": reaction_pb2.Analysis.NMR_1H,
    "13C": reaction_pb2.Analysis.NMR_13C,
}


@dataclasses.dataclass(frozen=True)
class ParseIssue:
    """A span of the input that the parser could not read.

    Attributes:
        start: Offset of the span's first character in the text given to the parser.
        end: Offset one past the span's last character.
        text: The span itself, as given.
        reason: Why it was not read.
    """

    start: int
    end: int
    text: str
    reason: str


@dataclasses.dataclass(frozen=True)
class NmrParseResult:
    """One NMR spectrum read from text.

    Attributes:
        text: The text given to the parser.
        spectrum: What was read. Its ``text`` field holds the span of ``text`` the
            spectrum was read from.
        issues: Spans of ``text`` that were not read.
    """

    text: str
    spectrum: reaction_pb2.NmrSpectrum
    issues: tuple[ParseIssue, ...]


@dataclasses.dataclass(frozen=True)
class NmrSpectraParseResult:
    """Every NMR spectrum read from a characterization paragraph.

    Attributes:
        text: The text given to the parser.
        spectra: The spectra, in the order they appear.
        issues: Spans of ``text`` that were not read, in order, including any text that
            belongs to no spectrum.
    """

    text: str
    spectra: tuple[reaction_pb2.NmrSpectrum, ...]
    issues: tuple[ParseIssue, ...]


@dataclasses.dataclass(frozen=True)
class _Header:
    """Where a spectrum's header lies in the translated text."""

    start: int
    end: int
    nucleus: str
    decoupling: tuple[int, int] | None
    conditions: tuple[int, int] | None
    solvent: tuple[int, int] | None
    unclosed: bool


class _Reader:
    """One input string, its translation, and the issues found in it."""

    def __init__(self, text: str) -> None:
        self.text = text
        self.translated = text.translate(_TRANSLATION)
        self.issues: list[ParseIssue] = []

    def report(self, start: int, end: int, reason: str) -> None:
        """Records ``text[start:end]``, trimmed of whitespace, as unread."""
        start, end = self.strip(start, end)
        if start < end:
            self.issues.append(ParseIssue(start, end, self.text[start:end], reason))

    def strip(self, start: int, end: int) -> tuple[int, int]:
        """Returns ``(start, end)`` narrowed past surrounding whitespace."""
        while start < end and self.translated[start].isspace():
            start += 1
        while end > start and self.translated[end - 1].isspace():
            end -= 1
        return start, end

    def split(self, start: int, end: int) -> list[tuple[int, int]]:
        """Splits ``[start, end)`` at commas and semicolons outside brackets."""
        spans = []
        depth = 0
        item_start = start
        for position in range(start, end):
            character = self.translated[position]
            if character in "([{":
                depth += 1
            elif character in ")]}":
                depth = max(depth - 1, 0)
            elif character in ",;" and depth == 0:
                spans.append((item_start, position))
                item_start = position + 1
        spans.append((item_start, end))
        return spans

    def closing(self, opening: int, end: int) -> int | None:
        """Returns the offset of the parenthesis closing the one at ``opening``."""
        depth = 0
        for position in range(opening, end):
            character = self.translated[position]
            if character == "(":
                depth += 1
            elif character == ")":
                depth -= 1
                if depth == 0:
                    return position
        return None


def normalize_multiplicity(text: str) -> str | None:
    """Returns the canonical form of a reported multiplicity, or None if it is not one.

    The canonical forms are those ``NmrPeak.multiplicity`` documents: lowercase letter
    codes run together ("dd"), with "br " and "app " prefixes ("br s", "app t"), "br"
    alone for a broad peak, and spin systems in capitals ("ABq", "AA'BB'"). A canonical
    form normalizes to itself.

    Args:
        text: A multiplicity as reported, e.g., "brs", "doublet of doublets", "app. t".

    Returns:
        The canonical form, or None if ``text`` is not a multiplicity.
    """
    words = text.translate(_TRANSLATION).strip()
    spin_system = _SPIN_SYSTEM.fullmatch(words)
    if spin_system is not None:
        return spin_system["letters"] + ("q" if spin_system["quartet"] else "")
    remainder = words.lower()
    broad = apparent = False
    while (prefix := _MULTIPLICITY_PREFIX.match(remainder)) is not None:
        if prefix["word"].startswith(("app", "pseudo")):
            apparent = True
        else:
            broad = True
        remainder = remainder[prefix.end() :]
    suffix = _MULTIPLICITY_SUFFIX.search(remainder)
    if suffix is not None:
        broad = True
        remainder = remainder[: suffix.start()]
    base = _multiplicity_base(remainder.strip().rstrip("."))
    if base is None and remainder.startswith("b"):
        base = _multiplicity_base(remainder[1:].strip().rstrip("."))
        broad = base is not None
    if base is None:
        if broad and not remainder.strip():
            return "app br" if apparent else "br"
        return None
    parts = []
    if apparent:
        parts.append("app")
    if broad:
        parts.append("br")
    parts.append(base)
    return " ".join(parts)


def _multiplicity_base(text: str) -> str | None:
    """Returns the letter code for a multiplicity without prefixes, or None."""
    codes = []
    for part in text.split(" of "):
        word = part.strip()
        if len(word) > 2 and word.endswith("s") and word[:-1] in _MULTIPLICITY_WORDS:
            word = word[:-1]
        codes.append(_MULTIPLICITY_WORDS.get(word, word))
    base = "".join(codes)
    if base and _MULTIPLICITY_BASE.fullmatch(base):
        return base
    return None


def nmr_analysis(spectrum: reaction_pb2.NmrSpectrum) -> reaction_pb2.Analysis:
    """Returns an Analysis of the NMR type matching ``spectrum``'s nucleus.

    Args:
        spectrum: A spectrum, e.g., from ``parse_nmr``.

    Returns:
        An Analysis of type NMR_1H or NMR_13C, or NMR_OTHER with the nucleus named in
        its details, holding a copy of ``spectrum``.
    """
    analysis_type = _NMR_ANALYSIS_TYPES.get(
        spectrum.nucleus, reaction_pb2.Analysis.NMR_OTHER
    )
    analysis = reaction_pb2.Analysis(type=analysis_type)
    analysis.nmr_spectrum.CopyFrom(spectrum)
    if analysis_type == reaction_pb2.Analysis.NMR_OTHER:
        analysis.details = f"{spectrum.nucleus} NMR"
    return analysis


def parse_nmr(text: str, nucleus: str | None = None) -> NmrParseResult:
    """Reads one NMR spectrum from text such as a journal's characterization data.

    Args:
        text: The spectrum, e.g., "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H)". Text before
            the header, and anything after the peak list, is reported as an issue.
        nucleus: The observed nucleus (e.g., "1H"), used only when ``text`` has no
            header, as in "δ 7.26 (s, 1H)".

    Returns:
        The spectrum, with every span of ``text`` that was not read.
    """
    reader = _Reader(text)
    match = _HEADER_START.search(reader.translated)
    if match is None:
        if nucleus is None:
            reader.report(0, len(text), "no NMR header, and no nucleus given")
            spectrum = reaction_pb2.NmrSpectrum(text=text.strip())
            return NmrParseResult(text, spectrum, tuple(reader.issues))
        start, _ = reader.strip(0, len(text))
        delta = _DELTA.match(reader.translated, start)
        assert delta is not None  # Every part of the pattern is optional.
        header = _Header(start, delta.end(), nucleus, None, None, None, unclosed=False)
    else:
        reader.report(0, match.start(), "text before the NMR header")
        header = _read_header(reader, match, len(text))
    spectrum = _read_spectrum(reader, header, len(text))
    issues = sorted(reader.issues, key=lambda issue: issue.start)
    return NmrParseResult(text, spectrum, tuple(issues))


def parse_nmr_spectra(text: str) -> NmrSpectraParseResult:
    """Reads every NMR spectrum in a characterization paragraph.

    Each spectrum starts at its header ("1H NMR ...", "13C{1H} NMR ...", "δH ...") and
    runs to the next. Text before the first header, and anything after a spectrum's
    peak list (such as IR or HRMS data), is reported as an issue.

    Args:
        text: The paragraph, e.g., "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H); 13C NMR
            (101 MHz, CDCl3) δ 128.5."

    Returns:
        The spectra in order, with every span of ``text`` that was not read.
    """
    reader = _Reader(text)
    headers = []
    position = 0
    while (match := _HEADER_START.search(reader.translated, position)) is not None:
        header = _read_header(reader, match, len(text))
        headers.append(header)
        position = header.end
    if not headers:
        reader.report(0, len(text), "no NMR header")
        return NmrSpectraParseResult(text, (), tuple(reader.issues))
    reader.report(0, headers[0].start, "text before the first NMR header")
    spectra = []
    for index, header in enumerate(headers):
        end = headers[index + 1].start if index + 1 < len(headers) else len(text)
        spectra.append(_read_spectrum(reader, header, end))
    issues = sorted(reader.issues, key=lambda issue: issue.start)
    return NmrSpectraParseResult(text, tuple(spectra), tuple(issues))


def _read_header(reader: _Reader, match: re.Match[str], end: int) -> _Header:
    """Locates the parts of the header whose start ``match`` found.

    Args:
        reader: The input.
        match: A match of ``_HEADER_START``.
        end: Offset the header cannot extend past.

    Returns:
        The header's spans; its ``end`` is where the peak list starts.
    """
    translated = reader.translated
    if match["element"]:
        nucleus = _ELEMENT_NUCLEI[match["element"]]
        decoupling = None
    else:
        nucleus = match["nucleus"]
        decoupling = match.span("decoupling") if match["decoupling"] else None
    position = match.end()
    conditions = None
    unclosed = False
    opening = _OPEN_CONDITIONS.match(translated, position, end)
    if opening is not None:
        closing = reader.closing(opening.end() - 1, end)
        if closing is None:
            unclosed = True
            conditions = (opening.end() - 1, end)
            position = end
        else:
            conditions = (opening.end(), closing)
            position = closing + 1
    solvent = None
    in_solvent = _IN_SOLVENT.match(translated, position, end)
    if in_solvent is not None:
        solvent = in_solvent.span("solvent")
        position = in_solvent.end()
    delta = _DELTA.match(translated, position, end)
    assert delta is not None  # Every part of the pattern is optional.
    return _Header(
        start=match.start(),
        end=delta.end(),
        nucleus=nucleus,
        decoupling=decoupling,
        conditions=conditions,
        solvent=solvent,
        unclosed=unclosed,
    )


def _read_spectrum(
    reader: _Reader, header: _Header, end: int
) -> reaction_pb2.NmrSpectrum:
    """Reads the spectrum whose header is ``header`` and whose text ends at ``end``."""
    spectrum = reaction_pb2.NmrSpectrum(nucleus=header.nucleus)
    if header.decoupling is not None:
        _read_decoupling(reader, spectrum, *header.decoupling)
    if header.unclosed:
        assert header.conditions is not None  # Type hint.
        reader.report(*header.conditions, "unclosed parenthesis")
    elif header.conditions is not None:
        _read_conditions(reader, spectrum, *header.conditions)
    if header.solvent is not None:
        if spectrum.solvent:
            reader.report(*header.solvent, "second solvent")
        else:
            spectrum.solvent = reader.translated[slice(*header.solvent)]
    consumed = _read_peaks(reader, spectrum, header.end, end)
    text_start, text_end = reader.strip(header.start, max(consumed, header.end))
    spectrum.text = reader.text[text_start:text_end].rstrip(",;")
    return spectrum


def _read_decoupling(
    reader: _Reader, spectrum: reaction_pb2.NmrSpectrum, start: int, end: int
) -> None:
    """Reads the braces of a header such as "13C{1H}" into ``decoupled_nuclei``."""
    for braces in _BRACES.finditer(reader.translated, start, end):
        for span in reader.split(*braces.span(1)):
            item_start, item_end = reader.strip(*span)
            if item_start == item_end:
                continue
            nucleus = reader.translated[item_start:item_end]
            nucleus = _ELEMENT_NUCLEI.get(nucleus, nucleus)
            if _NUCLEUS.fullmatch(nucleus):
                spectrum.decoupled_nuclei.append(nucleus)
            else:
                reader.report(item_start, item_end, "decoupled nucleus not recognized")


def _read_conditions(
    reader: _Reader, spectrum: reaction_pb2.NmrSpectrum, start: int, end: int
) -> None:
    """Reads the parenthesized conditions of a header, e.g., "(400 MHz, CDCl3)"."""
    for span in reader.split(start, end):
        item_start, item_end = reader.strip(*span)
        if item_start == item_end:
            continue
        item = reader.translated[item_start:item_end]
        if (frequency := _FREQUENCY.fullmatch(item)) is not None:
            if spectrum.HasField("frequency_megahertz"):
                reader.report(item_start, item_end, "second frequency")
            else:
                spectrum.frequency_megahertz = float(frequency["value"])
        elif (temperature := _TEMPERATURE.fullmatch(item)) is not None:
            if spectrum.HasField("temperature"):
                reader.report(item_start, item_end, "second temperature")
            else:
                spectrum.temperature.value = float(temperature["value"])
                spectrum.temperature.units = (
                    reaction_pb2.Temperature.KELVIN
                    if temperature["units"] == "K"
                    else reaction_pb2.Temperature.CELSIUS
                )
        elif (decoupled := _DECOUPLED.fullmatch(item)) is not None:
            spectrum.decoupled_nuclei.append(decoupled["nucleus"])
        elif item.lower() == "ppm":
            continue
        elif _SOLVENT.search(item) is not None:
            if spectrum.solvent:
                reader.report(item_start, item_end, "second solvent")
            else:
                spectrum.solvent = item
        else:
            reader.report(item_start, item_end, "condition not recognized")


def _read_peaks(
    reader: _Reader, spectrum: reaction_pb2.NmrSpectrum, start: int, end: int
) -> int:
    """Reads the peak list in ``[start, end)`` into ``spectrum.peaks``.

    The list ends at the first item that does not start with a chemical shift; the rest
    of ``[start, end)`` from that item on is reported.

    Args:
        reader: The input.
        spectrum: Where the peaks are written.
        start: Where the peak list starts.
        end: Where the spectrum's text ends.

    Returns:
        The offset just past the last item read.
    """
    translated = reader.translated
    element = spectrum.nucleus.lstrip("0123456789")
    consumed = start
    for span in reader.split(start, end):
        item_start, item_end = reader.strip(*span)
        if item_start == item_end or _AFTER_PEAK.fullmatch(
            translated, item_start, item_end
        ):
            continue
        position = item_start
        read_any = False
        while True:
            conjunction = _AND.match(translated, position, item_end)
            shift_start = position if conjunction is None else conjunction.end()
            shift = _SHIFT.match(translated, shift_start, item_end)
            if shift is None:
                break
            position = _read_peak(
                reader, spectrum.peaks.add(), shift, item_end, element
            )
            after = _AFTER_PEAK.match(translated, position, item_end)
            assert after is not None  # Every part of the pattern is optional.
            position = after.end()
            read_any = True
        if not read_any:
            reader.report(item_start, end, "not part of the peak list")
            return consumed
        reader.report(position, item_end, "text after the peak")
        consumed = item_end
    return consumed


def _read_peak(
    reader: _Reader,
    peak: reaction_pb2.NmrPeak,
    shift: re.Match[str],
    end: int,
    element: str,
) -> int:
    """Reads one peak, starting from its chemical shift.

    Args:
        reader: The input.
        peak: Where the peak is written.
        shift: A match of ``_SHIFT`` at the start of the peak.
        end: Where the peak's item ends.
        element: The observed element, e.g., "H"; an integration counting another is
            reported. Empty when the nucleus is unknown, which accepts any.

    Returns:
        The offset just past the peak.
    """
    first = float(shift["first"])
    if shift["second"] is None:
        peak.chemical_shift = first
    else:
        second = float(shift["second"])
        peak.chemical_shift_minimum = min(first, second)
        peak.chemical_shift_maximum = max(first, second)
    position, _ = reader.strip(shift.end(), end)
    if position < end and reader.translated[position] == "(":
        closing = reader.closing(position, end)
        if closing is None:
            reader.report(position, end, "unclosed parenthesis")
            return end
        _read_annotation(reader, peak, position + 1, closing, element)
        return closing + 1
    return shift.end()


def _read_annotation(
    reader: _Reader, peak: reaction_pb2.NmrPeak, start: int, end: int, element: str
) -> None:
    """Reads what a peak's parentheses hold, e.g., "d, J = 8.0 Hz, 2H, ArH".

    Args:
        reader: The input.
        peak: Where the peak is written.
        start: Offset just past the opening parenthesis.
        end: Offset of the closing parenthesis.
        element: The observed element, as for ``_read_peak``.
    """
    translated = reader.translated
    remainders = []
    position = start
    for coupling in _COUPLING.finditer(translated, start, end):
        remainders.append((position, coupling.start()))
        label = coupling["label"]
        for value in re.findall(r"\d+(?:\.\d+)?", coupling["values"]):
            peak.couplings.add(
                constant_hertz=float(value), label="" if label == "J" else label
            )
        position = coupling.end()
    remainders.append((position, end))
    assignments = []
    for remainder in remainders:
        for span in reader.split(*remainder):
            item_start, item_end = reader.strip(*span)
            if item_start == item_end:
                continue
            item = translated[item_start:item_end]
            if (multiplicity := normalize_multiplicity(item)) is not None:
                _add_multiplicity(reader, peak, multiplicity, item_start, item_end)
            elif (integration := _INTEGRATION.fullmatch(item)) is not None:
                counted = integration["element"]
                if peak.HasField("integration"):
                    reader.report(item_start, item_end, "second integration")
                elif counted and element and counted != element:
                    reader.report(
                        item_start, item_end, "integration of another element"
                    )
                else:
                    peak.integration = float(
                        integration["count"] or integration["times"]
                    )
            elif _LOOKS_LIKE_COUPLING.search(item) is not None:
                reader.report(item_start, item_end, "coupling not readable")
            elif _BARE_NUMBER.fullmatch(item) is not None:
                reader.report(item_start, item_end, "number without a meaning")
            else:
                assignments.append(item)
    if assignments:
        peak.assignment = ", ".join(assignments)


def _add_multiplicity(
    reader: _Reader, peak: reaction_pb2.NmrPeak, multiplicity: str, start: int, end: int
) -> None:
    """Sets ``peak.multiplicity``, merging a separate "br" as in "s, br"."""
    if not peak.multiplicity:
        peak.multiplicity = multiplicity
        return
    merged = None
    if multiplicity == "br":
        merged = normalize_multiplicity(f"br {peak.multiplicity}")
    elif peak.multiplicity == "br":
        merged = normalize_multiplicity(f"br {multiplicity}")
    if merged is None:
        reader.report(start, end, "second multiplicity")
    else:
        peak.multiplicity = merged

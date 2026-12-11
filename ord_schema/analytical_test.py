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

"""Tests for ord_schema.analytical.

The fixtures are written in the forms journals' supporting information prints:
MestReNova's default output, ACS and Wiley house styles, the RSC's "δH" style, and the
Unicode a copy from a PDF carries (superscript and subscript digits, minus signs, en
dashes, non-breaking spaces).
"""

import pytest

from ord_schema import analytical, validations
from ord_schema.proto import reaction_pb2

CLEAN_SPECTRA = [
    pytest.param(
        "1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.0 Hz, 2H), 3.85 (s, 3H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 7.26,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.0}],
                    "integration": 2,
                },
                {"chemical_shift": 3.85, "multiplicity": "s", "integration": 3},
            ],
        },
        id="acs",
    ),
    pytest.param(
        "1H NMR (400 MHz, Chloroform-d) δ 7.36 – 7.25 (m, 5H), 4.52 (s, 2H), "
        "3.40 (s, 3H).",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "Chloroform-d",
            "peaks": [
                {
                    "chemical_shift_minimum": 7.25,
                    "chemical_shift_maximum": 7.36,
                    "multiplicity": "m",
                    "integration": 5,
                },
                {"chemical_shift": 4.52, "multiplicity": "s", "integration": 2},
                {"chemical_shift": 3.40, "multiplicity": "s", "integration": 3},
            ],
        },
        id="mestrenova-range",
    ),
    pytest.param(
        "13C{1H} NMR (126 MHz, CDCl3) δ 162.4 (d, JC–F = 247.0 Hz), "
        "115.3 (d, 2JCF = 21.6 Hz), 130.2 (d, J = 8.1 Hz, 2C), 55.2.",
        {
            "nucleus": "13C",
            "decoupled_nuclei": ["1H"],
            "frequency_megahertz": 126,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 162.4,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 247.0, "label": "JC-F"}],
                },
                {
                    "chemical_shift": 115.3,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 21.6, "label": "2JCF"}],
                },
                {
                    "chemical_shift": 130.2,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.1}],
                    "integration": 2,
                },
                {"chemical_shift": 55.2},
            ],
        },
        id="carbon-fluorine-couplings",
    ),
    pytest.param(
        "δH (500 MHz; CDCl3) 7.41 (2 H, d, J 8.5, ArH), 6.89 (2 H, d, J 8.5, ArH), "
        "3.81 (3 H, s, OMe)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 500,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 7.41,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.5}],
                    "integration": 2,
                    "assignment": "ArH",
                },
                {
                    "chemical_shift": 6.89,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.5}],
                    "integration": 2,
                    "assignment": "ArH",
                },
                {
                    "chemical_shift": 3.81,
                    "multiplicity": "s",
                    "integration": 3,
                    "assignment": "OMe",
                },
            ],
        },
        id="rsc",
    ),
    pytest.param(
        "19F NMR (376 MHz, CDCl3) δ −62.4 (s, 3F), −113.6 – −113.8 (m, 1F).",
        {
            "nucleus": "19F",
            "frequency_megahertz": 376,
            "solvent": "CDCl3",
            "peaks": [
                {"chemical_shift": -62.4, "multiplicity": "s", "integration": 3},
                {
                    "chemical_shift_minimum": -113.8,
                    "chemical_shift_maximum": -113.6,
                    "multiplicity": "m",
                    "integration": 1,
                },
            ],
        },
        id="fluorine-negative-shifts",
    ),
    pytest.param(
        "31P{1H} NMR (162 MHz, CDCl3) δ 29.5.",
        {
            "nucleus": "31P",
            "decoupled_nuclei": ["1H"],
            "frequency_megahertz": 162,
            "solvent": "CDCl3",
            "peaks": [{"chemical_shift": 29.5}],
        },
        id="phosphorus",
    ),
    pytest.param(
        "¹H NMR (500 MHz, DMSO-d₆) δ 10.21 (br s, 1H, NH), 8.02 (d, J = 8.6 Hz, 2H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 500,
            "solvent": "DMSO-d6",
            "peaks": [
                {
                    "chemical_shift": 10.21,
                    "multiplicity": "br s",
                    "integration": 1,
                    "assignment": "NH",
                },
                {
                    "chemical_shift": 8.02,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.6}],
                    "integration": 2,
                },
            ],
        },
        id="pdf-superscripts-and-subscripts",
    ),
    pytest.param(
        "1H NMR (600 MHz, CD3OD, 298 K) δ 4.12 (q, J = 7.1 Hz, 2H), "
        "1.25 (t, J = 7.1 Hz, 3H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 600,
            "solvent": "CD3OD",
            "temperature": {"value": 298, "units": "KELVIN"},
            "peaks": [
                {
                    "chemical_shift": 4.12,
                    "multiplicity": "q",
                    "couplings": [{"constant_hertz": 7.1}],
                    "integration": 2,
                },
                {
                    "chemical_shift": 1.25,
                    "multiplicity": "t",
                    "couplings": [{"constant_hertz": 7.1}],
                    "integration": 3,
                },
            ],
        },
        id="temperature-kelvin",
    ),
    pytest.param(
        "1H NMR (CDCl3, 300 MHz, 25 °C) δ (ppm): 7.18 (dd, J1 = 8.4 Hz, J2 = 2.1 Hz, "
        "1H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 300,
            "solvent": "CDCl3",
            "temperature": {"value": 25, "units": "CELSIUS"},
            "peaks": [
                {
                    "chemical_shift": 7.18,
                    "multiplicity": "dd",
                    "couplings": [
                        {"constant_hertz": 8.4, "label": "J1"},
                        {"constant_hertz": 2.1, "label": "J2"},
                    ],
                    "integration": 1,
                },
            ],
        },
        id="solvent-first-and-numbered-couplings",
    ),
    pytest.param(
        "1H NMR (400 MHz, CDCl3): δ = 7.52 (2H, d, J = 8.0 Hz), 2.41 (3H, s)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 7.52,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.0}],
                    "integration": 2,
                },
                {"chemical_shift": 2.41, "multiplicity": "s", "integration": 3},
            ],
        },
        id="integration-first",
    ),
    pytest.param(
        "1H NMR (400 MHz, CDCl3) δ 7.21 (app t, J = 7.6 Hz, 1H), "
        "4.05 (ddd, J = 13.2, 6.8, 2.1 Hz, 1H), 1.58 (s, br, 1H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 7.21,
                    "multiplicity": "app t",
                    "couplings": [{"constant_hertz": 7.6}],
                    "integration": 1,
                },
                {
                    "chemical_shift": 4.05,
                    "multiplicity": "ddd",
                    "couplings": [
                        {"constant_hertz": 13.2},
                        {"constant_hertz": 6.8},
                        {"constant_hertz": 2.1},
                    ],
                    "integration": 1,
                },
                {"chemical_shift": 1.58, "multiplicity": "br s", "integration": 1},
            ],
        },
        id="apparent-three-couplings-and-trailing-broad",
    ),
    pytest.param(
        "1H-NMR (500 MHz, CDCl3): 7.40-7.28 (m, 5H), 5.30 (br s, 1H, NH), "
        "1.43 (s, 9H, C(CH3)3) and 1.20 (d, J = 6.9 Hz, 6H) ppm.",
        {
            "nucleus": "1H",
            "frequency_megahertz": 500,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift_minimum": 7.28,
                    "chemical_shift_maximum": 7.40,
                    "multiplicity": "m",
                    "integration": 5,
                },
                {
                    "chemical_shift": 5.30,
                    "multiplicity": "br s",
                    "integration": 1,
                    "assignment": "NH",
                },
                {
                    "chemical_shift": 1.43,
                    "multiplicity": "s",
                    "integration": 9,
                    "assignment": "C(CH3)3",
                },
                {
                    "chemical_shift": 1.20,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 6.9}],
                    "integration": 6,
                },
            ],
        },
        id="hyphenated-header-nested-assignment-and-conjunction",
    ),
    pytest.param(
        "13C NMR (101 MHz, CDCl3) δ 170.1, 144.3, 128.5 (2C), 127.9 (2 × CH), "
        "55.2 ppm.",
        {
            "nucleus": "13C",
            "frequency_megahertz": 101,
            "solvent": "CDCl3",
            "peaks": [
                {"chemical_shift": 170.1},
                {"chemical_shift": 144.3},
                {"chemical_shift": 128.5, "integration": 2},
                {"chemical_shift": 127.9, "assignment": "2 × CH"},
                {"chemical_shift": 55.2},
            ],
        },
        id="carbon-list",
    ),
    pytest.param(
        "1H NMR (400 MHz, CDCl3) δ 4.62 (ABq, J = 12.0 Hz, 2H), 7.10 (AA′BB′, 4H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 4.62,
                    "multiplicity": "ABq",
                    "couplings": [{"constant_hertz": 12.0}],
                    "integration": 2,
                },
                {"chemical_shift": 7.10, "multiplicity": "AA'BB'", "integration": 4},
            ],
        },
        id="spin-systems",
    ),
    pytest.param(
        "13C NMR (101 MHz, CDCl3, 1H-decoupled) δ 124.1 (q, J = 272.0 Hz, CF3)",
        {
            "nucleus": "13C",
            "decoupled_nuclei": ["1H"],
            "frequency_megahertz": 101,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 124.1,
                    "multiplicity": "q",
                    "couplings": [{"constant_hertz": 272.0}],
                    "assignment": "CF3",
                },
            ],
        },
        id="decoupling-as-a-condition",
    ),
    pytest.param(
        "1H NMR (400 MHz) in CDCl3: δ 7.26 (s, 1H); 3.05 (septet, J = 6.9 Hz, 1H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {"chemical_shift": 7.26, "multiplicity": "s", "integration": 1},
                {
                    "chemical_shift": 3.05,
                    "multiplicity": "sept",
                    "couplings": [{"constant_hertz": 6.9}],
                    "integration": 1,
                },
            ],
        },
        id="solvent-after-in-and-semicolons",
    ),
    pytest.param(
        "1H NMR (400\u00a0MHz, CDCl3) \U0001d6ff 7.26 "
        "(d, \U0001d43d\u2009=\u20098.0\u00a0Hz, 2H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {
                    "chemical_shift": 7.26,
                    "multiplicity": "d",
                    "couplings": [{"constant_hertz": 8.0}],
                    "integration": 2,
                },
            ],
        },
        id="pdf-italic-symbols-and-thin-spaces",
    ),
    pytest.param(
        "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H) 3.85 (s, 3H)",
        {
            "nucleus": "1H",
            "frequency_megahertz": 400,
            "solvent": "CDCl3",
            "peaks": [
                {"chemical_shift": 7.26, "multiplicity": "s", "integration": 1},
                {"chemical_shift": 3.85, "multiplicity": "s", "integration": 3},
            ],
        },
        id="missing-comma-between-peaks",
    ),
]


def _spectrum(text, fields):
    spectrum = reaction_pb2.NmrSpectrum(**fields)
    spectrum.text = text
    return spectrum


@pytest.mark.parametrize(("text", "fields"), CLEAN_SPECTRA)
def test_parse_nmr(text, fields):
    result = analytical.parse_nmr(text)
    assert result.issues == ()
    assert result.text == text
    assert result.spectrum == _spectrum(text, fields)


@pytest.mark.parametrize(("text", "fields"), CLEAN_SPECTRA)
def test_parsed_spectra_validate(text, fields):
    del fields  # Unused.
    analysis = analytical.nmr_analysis(analytical.parse_nmr(text).spectrum)
    output = validations.validate_message(analysis, raise_on_error=False)
    assert output.errors == []
    assert output.warnings == []


def test_parse_nmr_without_header():
    result = analytical.parse_nmr("δ 7.26 (s, 1H), 2.10 (s, 3H).", nucleus="1H")
    assert result.issues == ()
    assert result.spectrum == _spectrum(
        "δ 7.26 (s, 1H), 2.10 (s, 3H).",
        {
            "nucleus": "1H",
            "peaks": [
                {"chemical_shift": 7.26, "multiplicity": "s", "integration": 1},
                {"chemical_shift": 2.10, "multiplicity": "s", "integration": 3},
            ],
        },
    )


def test_parse_nmr_without_header_or_nucleus():
    text = "7.26 (s, 1H)"
    result = analytical.parse_nmr(text)
    assert result.spectrum == reaction_pb2.NmrSpectrum(text=text)
    assert result.issues == (
        analytical.ParseIssue(0, 12, text, "no NMR header, and no nucleus given"),
    )


@pytest.mark.parametrize(
    ("text", "issues", "peak_count"),
    [
        pytest.param(
            "δH (400 MHz; CDCl3; Me4Si) 7.26 (2 H, d, J 8.5, ArH)",
            [("Me4Si", "condition not recognized")],
            1,
            id="reference-compound",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3, mixture of rotamers) δ 4.50 (m, 0.6H), "
            "4.35 (m, 0.4H)",
            [("mixture of rotamers", "condition not recognized")],
            2,
            id="rotamers",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3, DMSO-d6) δ 7.26 (s, 1H)",
            [("DMSO-d6", "second solvent")],
            1,
            id="second-solvent",
        ),
        pytest.param(
            "Compound 3a: 1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H)",
            [("Compound 3a:", "text before the NMR header")],
            1,
            id="leading-label",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = n.d. Hz, 1H)",
            [("J = n.d. Hz", "coupling not readable")],
            1,
            id="unreadable-coupling",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (d, 8.0, 1H)",
            [("8.0", "number without a meaning")],
            1,
            id="bare-number",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (s, d, 1H)",
            [("d", "second multiplicity")],
            1,
            id="second-multiplicity",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H, 2H)",
            [("2H", "second integration")],
            1,
            id="second-integration",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.0 Hz, 2H, 3.85 (s, 3H)",
            [("(d, J = 8.0 Hz, 2H, 3.85 (s, 3H)", "unclosed parenthesis")],
            1,
            id="unclosed-peak-parenthesis",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3 δ 7.26 (s, 1H)",
            [("(400 MHz, CDCl3 δ 7.26 (s, 1H)", "unclosed parenthesis")],
            0,
            id="unclosed-header-parenthesis",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26* (s, 1H), 3.85 (s, 3H)",
            [("* (s, 1H)", "text after the peak")],
            2,
            id="footnote-mark",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 1H), ca. 3.5 (br, 1H), 2.10 (s, 3H)",
            [("ca. 3.5 (br, 1H), 2.10 (s, 3H)", "not part of the peak list")],
            1,
            id="peak-list-ends-at-a-non-peak",
        ),
        pytest.param(
            "1H NMR (400 MHz, CDCl3) δ 7.26 (s, 3F)",
            [("3F", "integration of another element")],
            1,
            id="integration-of-another-element",
        ),
        pytest.param(
            "13C{X} NMR (101 MHz, CDCl3) δ 128.5",
            [("X", "decoupled nucleus not recognized")],
            1,
            id="decoupled-nucleus",
        ),
        pytest.param(
            "1H NMR (400 MHz, 500 MHz, 298 K, 300 K, CDCl3) δ 7.26 (s, 1H)",
            [("500 MHz", "second frequency"), ("300 K", "second temperature")],
            1,
            id="repeated-conditions",
        ),
    ],
)
def test_parse_nmr_reports_what_it_cannot_read(text, issues, peak_count):
    result = analytical.parse_nmr(text)
    assert [(issue.text, issue.reason) for issue in result.issues] == issues
    for issue in result.issues:
        assert text[issue.start : issue.end] == issue.text
    assert len(result.spectrum.peaks) == peak_count


def test_parse_nmr_keeps_what_it_reads_beside_an_issue():
    result = analytical.parse_nmr(
        "1H NMR (400 MHz, CDCl3, mixture of rotamers) δ 4.50 (m, 0.6H), "
        "4.35 (m, minor rotamer)"
    )
    assert result.spectrum.solvent == "CDCl3"
    assert [peak.integration for peak in result.spectrum.peaks] == pytest.approx(
        [0.6, 0.0]
    )
    assert result.spectrum.peaks[1].assignment == "minor rotamer"


def test_parse_nmr_spectra():
    text = (
        "White solid. 1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.0 Hz, 2H), "
        "3.85 (s, 3H); 13C{1H} NMR (101 MHz, CDCl3) δ 159.0, 55.3; "
        "19F NMR (376 MHz, CDCl3) δ −62.4 (s); IR (film) ν 2950, 1720 cm−1; "
        "HRMS (ESI) m/z: [M+H]+ calcd for C8H11O 123.0804; found 123.0806."
    )
    result = analytical.parse_nmr_spectra(text)
    assert result.text == text
    assert [spectrum.nucleus for spectrum in result.spectra] == ["1H", "13C", "19F"]
    assert [spectrum.text for spectrum in result.spectra] == [
        "1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.0 Hz, 2H), 3.85 (s, 3H)",
        "13C{1H} NMR (101 MHz, CDCl3) δ 159.0, 55.3",
        "19F NMR (376 MHz, CDCl3) δ −62.4 (s)",
    ]
    assert [len(spectrum.peaks) for spectrum in result.spectra] == [2, 2, 1]
    assert [(issue.text, issue.reason) for issue in result.issues] == [
        ("White solid.", "text before the first NMR header"),
        (
            "IR (film) ν 2950, 1720 cm−1; HRMS (ESI) m/z: [M+H]+ calcd for C8H11O "
            "123.0804; found 123.0806.",
            "not part of the peak list",
        ),
    ]


def test_parse_nmr_spectra_rsc_paragraph():
    text = (
        "δH (400 MHz; CDCl3) 7.26 (1 H, s); δC (101 MHz; CDCl3) 128.5, 21.4; "
        "δF (376 MHz; CDCl3) −110.2."
    )
    result = analytical.parse_nmr_spectra(text)
    assert result.issues == ()
    assert [spectrum.nucleus for spectrum in result.spectra] == ["1H", "13C", "19F"]
    assert result.spectra[2].peaks[0].chemical_shift == pytest.approx(-110.2)


def test_parse_nmr_spectra_without_header():
    result = analytical.parse_nmr_spectra("HRMS (ESI) m/z 123.0806")
    assert result.spectra == ()
    assert result.issues == (
        analytical.ParseIssue(0, 23, "HRMS (ESI) m/z 123.0806", "no NMR header"),
    )


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("s", "s"),
        ("S", "s"),
        ("dd", "dd"),
        ("ddd", "ddd"),
        ("td", "td"),
        ("dm", "dm"),
        ("m", "m"),
        ("brs", "br s"),
        ("bs", "br s"),
        ("br. s", "br s"),
        ("br s", "br s"),
        ("broad singlet", "br s"),
        ("s br", "br s"),
        ("s (br)", "br s"),
        ("bd", "br d"),
        ("br", "br"),
        ("doublet of doublets", "dd"),
        ("doublet of triplets", "dt"),
        ("app t", "app t"),
        ("app. t", "app t"),
        ("apparent triplet", "app t"),
        ("pseudo-t", "app t"),
        ("quint", "p"),
        ("pentet", "p"),
        ("p", "p"),
        ("sextet", "sext"),
        ("hept", "sept"),
        ("sept", "sept"),
        ("ABq", "ABq"),
        ("AB q", "ABq"),
        ("AB quartet", "ABq"),
        ("AB system", "AB"),
        ("AA'BB'", "AA'BB'"),
        ("AA′BB′", "AA'BB'"),
        ("ABX", "ABX"),
        ("OCH3", None),
        ("NH", None),
        ("ArH", None),
        ("Bn", None),
        ("b", None),
        ("t-Bu", None),
        ("app", None),
        ("2H", None),
    ],
)
def test_normalize_multiplicity(text, expected):
    assert analytical.normalize_multiplicity(text) == expected
    if expected is not None:
        assert analytical.normalize_multiplicity(expected) == expected


@pytest.mark.parametrize(
    ("nucleus", "analysis_type", "details"),
    [
        ("1H", reaction_pb2.Analysis.NMR_1H, ""),
        ("13C", reaction_pb2.Analysis.NMR_13C, ""),
        ("19F", reaction_pb2.Analysis.NMR_OTHER, "19F NMR"),
    ],
)
def test_nmr_analysis(nucleus, analysis_type, details):
    spectrum = reaction_pb2.NmrSpectrum(nucleus=nucleus, peaks=[{"chemical_shift": 1}])
    analysis = analytical.nmr_analysis(spectrum)
    assert analysis.type == analysis_type
    assert analysis.details == details
    assert analysis.nmr_spectrum == spectrum

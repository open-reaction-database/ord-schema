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

"""Tests for ord_schema.surf."""

import io
import logging

import pytest
from rdkit import Chem

from ord_schema import updates, validations
from ord_schema.convert import surf
from ord_schema.proto import dataset_pb2, reaction_pb2

_Role = reaction_pb2.ReactionRole
_Analysis = reaction_pb2.Analysis
_Atmosphere = reaction_pb2.PressureConditions.Atmosphere
_Identifier = reaction_pb2.CompoundIdentifier

# One row in the layout of the reference template, with every column SURF defines.
TEMPLATE_ROW = {
    "rxn_id": "minisci_1",
    "source_id": "10.1021/jo9010624",
    "source_type": "publication",
    "rxn_date": "2023-08-09",
    "rxn_type": "alkylation",
    "rxn_name": "minisci",
    "rxn_tech": "standard",
    "temperature_deg_c": "60",
    "time_h": "0.5",
    "atmosphere": "AIR",
    "stirring_shaking": "STIR_BAR",
    "scale_mol": "0.0005",
    "concentration_mol_l": "0.1",
    "catalyst_1_cas": "7782-63-0",
    "catalyst_1_eq": "0.6",
    "catalyst_1_smiles": "[Fe].O=S(=O)(O)O.O",
    "reagent_1_cas": "7664-93-9",
    "reagent_1_eq": "3",
    "reagent_1_smiles": "O=S(=O)(O)O",
    "solvent_1_cas": "7732-18-5",
    "solvent_1_fraction": "0.06",
    "solvent_1_smiles": "O",
    "solvent_2_cas": "67-68-5",
    "solvent_2_fraction": "0.94",
    "solvent_2_smiles": "CS(C)=O",
    "startingmat_1_cas": "26272-85-5",
    "startingmat_1_eq": "2",
    "startingmat_1_smiles": "IC1COC1",
    "startingmat_2_eq": "1",
    "startingmat_2_lot": "L-17",
    "startingmat_2_name": "quinazoline",
    "startingmat_2_smiles": "c1ccc2ncncc2c1",
    "product_1_cas": "1180654-05-0",
    "product_1_ms": "HRMS (ESI) calcd 503.18, found 503.18",
    "product_1_nmr": "1H NMR (400 MHz, CDCl3) δ 8.01 (s, 1H)",
    "product_1_smiles": "c1ccc2nc(C3COC3)ncc2c1",
    "product_1_yield": "13",
    "product_1_yieldtype": "isolated",
    "provenance": (
        "Ada Lovelace ada@example.com 0000-0002-1825-0097 Analytical Engines Ltd."
    ),
    "comment": "dark brown solution",
    "procedure": "Stirred at 60 °C for 30 min.",
}


def _surf(*rows: dict[str, str]) -> str:
    """Returns SURF text whose header is every key of ``rows``, in first-seen order."""
    columns = list(dict.fromkeys(column for row in rows for column in row))
    lines = ["\t".join(columns)]
    lines.extend("\t".join(row.get(column, "") for column in columns) for row in rows)
    return "\n".join(lines) + "\n"


def _read(text: str, **kwargs) -> dataset_pb2.Dataset:
    """Reads SURF text."""
    return surf.surf_to_dataset(io.StringIO(text), **kwargs)


def _reaction(row: dict[str, str], **kwargs) -> reaction_pb2.Reaction:
    """Reads one SURF row."""
    dataset = _read(_surf(row), **kwargs)
    assert len(dataset.reactions) == 1
    return dataset.reactions[0]


def _components(reaction: reaction_pb2.Reaction) -> list[reaction_pb2.Compound]:
    """Returns the components of the reaction's one input."""
    assert list(reaction.inputs) == ["combined"]
    return list(reaction.inputs["combined"].components)


def _identifier(compound, identifier_type: int) -> str:
    """Returns the value of a compound's identifier of one type."""
    values = [i.value for i in compound.identifiers if i.type == identifier_type]
    assert len(values) == 1
    return values[0]


# ---------------------------------------------------------------------------
# SURF -> ORD
# ---------------------------------------------------------------------------


def test_template_row_validates():
    dataset = _read(
        _surf(TEMPLATE_ROW),
        name="SURF",
        description="Template row",
        created_date="2024-01-15",
    )
    validations.validate_datasets({"surf": dataset})


def test_reaction_identifiers():
    reaction = _reaction(TEMPLATE_ROW)
    assert [(i.type, i.details, i.value) for i in reaction.identifiers] == [
        (
            reaction_pb2.ReactionIdentifier.CUSTOM,
            updates.SUBMITTED_REACTION_ID_DETAILS,
            "minisci_1",
        ),
        (reaction_pb2.ReactionIdentifier.REACTION_TYPE, "SURF rxn_type", "alkylation"),
        (reaction_pb2.ReactionIdentifier.REACTION_TYPE, "SURF rxn_name", "minisci"),
    ]
    assert not reaction.reaction_id


def test_inputs_share_one_input_in_role_order():
    components = _components(_reaction(TEMPLATE_ROW))
    assert [c.reaction_role for c in components] == [
        _Role.REACTANT,
        _Role.REACTANT,
        _Role.REAGENT,
        _Role.CATALYST,
        _Role.SOLVENT,
        _Role.SOLVENT,
    ]
    first = components[0]
    assert [(i.type, i.value) for i in first.identifiers] == [
        (_Identifier.SMILES, "IC1COC1"),
        (_Identifier.CAS_NUMBER, "26272-85-5"),
    ]
    assert _identifier(components[1], _Identifier.NAME) == "quinazoline"
    assert components[1].source.lot == "L-17"


def test_equivalents_become_moles_and_fractions_become_volumes():
    components = _components(_reaction(TEMPLATE_ROW))
    moles = [
        (c.amount.moles.value, c.amount.moles.units)
        for c in components
        if c.reaction_role != _Role.SOLVENT
    ]
    millimole = reaction_pb2.Moles.MILLIMOLE
    assert moles == [
        (pytest.approx(1.0), millimole),
        (pytest.approx(0.5), millimole),
        (pytest.approx(1.5), millimole),
        (pytest.approx(0.3), millimole),
    ]
    # The reaction volume is 0.0005 mol / 0.1 mol/L = 5 mL.
    volumes = [
        (c.amount.volume.value, c.amount.volume.units)
        for c in components
        if c.reaction_role == _Role.SOLVENT
    ]
    milliliter = reaction_pb2.Volume.MILLILITER
    assert volumes == [
        (pytest.approx(0.3), milliliter),
        (pytest.approx(4.7), milliliter),
    ]


def test_conditions():
    reaction = _reaction(TEMPLATE_ROW)
    setpoint = reaction.conditions.temperature.setpoint
    assert (setpoint.value, setpoint.units) == (60, reaction_pb2.Temperature.CELSIUS)
    assert reaction.conditions.pressure.atmosphere.type == _Atmosphere.AIR
    assert reaction.conditions.stirring.type == reaction_pb2.StirringConditions.STIR_BAR
    time = reaction.outcomes[0].reaction_time
    assert (time.value, time.units) == (0.5, reaction_pb2.Time.HOUR)
    assert not reaction.conditions.details


def test_products_and_analyses():
    outcome = _reaction(TEMPLATE_ROW).outcomes[0]
    (product,) = outcome.products
    assert product.reaction_role == _Role.PRODUCT
    assert _identifier(product, _Identifier.CAS_NUMBER) == "1180654-05-0"
    yield_measurement, nmr, ms = product.measurements
    assert yield_measurement.type == reaction_pb2.ProductMeasurement.YIELD
    assert yield_measurement.percentage.value == 13
    isolated = outcome.analyses[yield_measurement.analysis_key]
    assert (isolated.type, isolated.details) == (_Analysis.WEIGHT, "isolated")
    assert isolated.is_of_isolated_species
    for measurement, analysis_type, column in (
        (nmr, _Analysis.NMR_1H, "product_1_nmr"),
        (ms, _Analysis.HRMS, "product_1_ms"),
    ):
        assert measurement.type == reaction_pb2.ProductMeasurement.IDENTITY
        analysis = outcome.analyses[measurement.analysis_key]
        assert (analysis.type, analysis.details) == (
            analysis_type,
            TEMPLATE_ROW[column],
        )


def test_provenance_notes_and_observations():
    reaction = _reaction(TEMPLATE_ROW, created_date="2024-01-15")
    provenance = reaction.provenance
    assert provenance.doi == "10.1021/jo9010624"
    assert provenance.experiment_start.value == "2023-08-09"
    assert provenance.record_created.time.value == "2024-01-15"
    assert provenance.record_created.person == reaction_pb2.Person(
        name="Ada Lovelace",
        email="ada@example.com",
        orcid="0000-0002-1825-0097",
        organization="Analytical Engines Ltd.",
    )
    metadata = {
        key: value.string_value for key, value in provenance.reaction_metadata.items()
    }
    assert metadata == {"source_type": "publication", "rxn_tech": "standard"}
    assert provenance.HasField("is_mined")
    assert not provenance.is_mined
    assert not provenance.HasField("experimenter")
    assert reaction.notes.procedure_details == TEMPLATE_ROW["procedure"]
    assert [o.comment for o in reaction.observations] == [TEMPLATE_ROW["comment"]]


def test_depositor_fills_rows_without_a_provenance_person(caplog):
    depositor = reaction_pb2.Person(name="Depositor", email="d@example.com")
    rows = [
        {"rxn_id": "a", "provenance": "Roche"},
        {"rxn_id": "b"},
        {"rxn_id": "c", "provenance": TEMPLATE_ROW["provenance"]},
    ]
    with caplog.at_level(logging.WARNING):
        dataset = _read(_surf(*rows), depositor=depositor)
    first, second, third = (r.provenance.record_created for r in dataset.reactions)
    assert first.details == "Roche"
    assert first.person == depositor
    assert second.person == depositor
    assert third.person.name == "Ada Lovelace"
    assert "provenance has no email address" in caplog.text


@pytest.mark.parametrize(
    ("source_id", "source_type", "field", "expected"),
    [
        (
            "https://doi.org/10.1021/jo9010624",
            "publication",
            "doi",
            "10.1021/jo9010624",
        ),
        ("https://example.com/paper", "publication", "publication_url", None),
        ("US 2010/0123456 A1", "patent", "patent", None),
    ],
)
def test_source_id(source_id, source_type, field, expected):
    reaction = _reaction(
        {"rxn_id": "a", "source_id": source_id, "source_type": source_type}
    )
    assert getattr(reaction.provenance, field) == (expected or source_id)
    assert "source_id" not in reaction.provenance.reaction_metadata


def test_unrecognized_source_id_is_metadata():
    reaction = _reaction({"rxn_id": "a", "source_id": "ELN-1234", "source_type": "eln"})
    metadata = reaction.provenance.reaction_metadata
    assert metadata["source_id"].string_value == "ELN-1234"
    assert metadata["source_type"].string_value == "eln"


def test_missing_cells_follow_the_reference_reader():
    row = {
        "rxn_id": "a",
        "temperature_deg_c": "NA",
        "atmosphere": "n/a",
        "time_h": "nan",
        "startingmat_1_smiles": "CCO",
        "startingmat_1_eq": "#N/A",
    }
    reaction = _reaction(row)
    assert not reaction.conditions.HasField("temperature")
    assert not reaction.conditions.HasField("pressure")
    assert not reaction.outcomes
    (component,) = _components(reaction)
    assert component.amount.unmeasured.details == "amount not reported in SURF"


def test_header_is_lowercased_and_short_rows_are_padded():
    text = "RXN_ID\tTemperature_Deg_C\tTime_h\nr1\t25\nr2\t30\t2\n"
    first, second = _read(text).reactions
    assert first.conditions.temperature.setpoint.value == 25
    assert not first.outcomes
    assert second.outcomes[0].reaction_time.value == 2


def test_blank_rows_are_skipped():
    text = "rxn_id\ttime_h\nr1\t1\n\t\n\nr2\t2\n"
    assert len(_read(text).reactions) == 2


def test_cells_beyond_the_header_are_reported(caplog):
    with caplog.at_level(logging.WARNING):
        dataset = _read("rxn_id\ttime_h\nr1\t1\textra\n")
    assert len(dataset.reactions) == 1
    assert "Cells beyond the last header column were dropped" in caplog.text


def test_repeated_header_raises():
    with pytest.raises(ValueError, match=r"repeats columns: time_h"):
        _read("rxn_id\ttime_h\tTIME_H\nr1\t1\t2\n")


def test_quoted_cells_keep_tabs_and_newlines():
    text = 'rxn_id\tprocedure\nr1\t"Line one.\tTabbed.\nLine two."\n'
    reaction = _read(text).reactions[0]
    assert reaction.notes.procedure_details == "Line one.\tTabbed.\nLine two."


def test_read_surf_strips_a_byte_order_mark(tmp_path):
    path = tmp_path / "bom.tsv"
    path.write_bytes(b"\xef\xbb\xbfrxn_id\ttime_h\nr1\t3\n")
    dataset = surf.read_surf(path, name="n", description="d")
    assert dataset.name == "n"
    assert dataset.description == "d"
    assert dataset.reactions[0].identifiers[0].value == "r1"
    assert dataset.reactions[0].outcomes[0].reaction_time.value == 3


def test_row_without_rxn_id_is_reported(caplog):
    with caplog.at_level(logging.WARNING):
        reaction = _reaction({"time_h": "1"})
    assert not reaction.identifiers
    assert "Row has no rxn_id (1 row; first: line 2)" in caplog.text


@pytest.mark.parametrize(
    ("text", "value", "precision", "units"),
    [
        ("60", 60, 0, reaction_pb2.Temperature.CELSIUS),
        ("-78", -78, 0, reaction_pb2.Temperature.CELSIUS),
        ("-.5", -0.5, 0, reaction_pb2.Temperature.CELSIUS),
        ("25-100", 62.5, 37.5, reaction_pb2.Temperature.CELSIUS),
        ("300 K", 300, 0, reaction_pb2.Temperature.KELVIN),
    ],
)
def test_temperature_values(text, value, precision, units):
    setpoint = _reaction({"temperature_deg_c": text}).conditions.temperature.setpoint
    assert (setpoint.value, setpoint.precision, setpoint.units) == (
        pytest.approx(value),
        pytest.approx(precision),
        units,
    )


def test_temperature_words():
    ambient = _reaction({"temperature_deg_c": "rt"}).conditions
    assert not ambient.temperature.HasField("setpoint")
    assert (
        ambient.temperature.control.type
        == reaction_pb2.TemperatureConditions.TemperatureControl.AMBIENT
    )
    assert _reaction({"temperature_deg_c": "reflux"}).conditions.reflux


def test_unparsed_condition_cells_are_kept_in_details(caplog):
    with caplog.at_level(logging.WARNING):
        reaction = _reaction({"temperature_deg_c": "hot", "time_h": "overnight"})
    assert reaction.conditions.details == "temperature_deg_c: hot; time_h: overnight"
    assert not reaction.outcomes
    assert "temperature_deg_c 'hot' is not a value" in caplog.text
    assert "time_h 'overnight' is not a value" in caplog.text


def test_time_with_its_own_unit():
    time = _reaction({"time_h": "30 min"}).outcomes[0].reaction_time
    assert (time.value, time.units) == (30, reaction_pb2.Time.MINUTE)


def test_time_with_a_leading_decimal_point():
    reaction = _reaction({"time_h": ".5"})
    time = reaction.outcomes[0].reaction_time
    assert (time.value, time.units) == (0.5, reaction_pb2.Time.HOUR)
    assert not reaction.conditions.details


@pytest.mark.parametrize(
    ("text", "atmosphere_type", "details"),
    [
        ("N2", _Atmosphere.NITROGEN, ""),
        ("ar", _Atmosphere.ARGON, ""),
        ("carbon dioxide", _Atmosphere.CARBON_DIOXIDE, ""),
        ("OXYGEN", _Atmosphere.OXYGEN, ""),
        ("inert", _Atmosphere.CUSTOM, "inert"),
        ("UNSPECIFIED", _Atmosphere.UNSPECIFIED, ""),
    ],
)
def test_atmosphere(text, atmosphere_type, details):
    atmosphere = _reaction({"atmosphere": text}).conditions.pressure.atmosphere
    assert (atmosphere.type, atmosphere.details) == (atmosphere_type, details)


@pytest.mark.parametrize(
    ("text", "method", "details"),
    [
        ("shaking", reaction_pb2.StirringConditions.AGITATION, ""),
        ("stir bar", reaction_pb2.StirringConditions.STIR_BAR, ""),
        ("st_", reaction_pb2.StirringConditions.CUSTOM, "st_"),
        ("unspecified", reaction_pb2.StirringConditions.UNSPECIFIED, ""),
    ],
)
def test_stirring(text, method, details):
    stirring = _reaction({"stirring_shaking": text}).conditions.stirring
    assert (stirring.type, stirring.details) == (method, details)


def test_equivalents_without_scale_are_unmeasured(caplog):
    row = {"startingmat_1_smiles": "CCO", "startingmat_1_eq": "1.5"}
    with caplog.at_level(logging.WARNING):
        (component,) = _components(_reaction(row))
    assert component.amount.unmeasured.type == reaction_pb2.UnmeasuredAmount.CUSTOM
    assert (
        component.amount.unmeasured.details == "1.5 equivalents; scale_mol not reported"
    )
    assert "Equivalents without a scale_mol" in caplog.text


def test_non_numeric_equivalents_are_unmeasured(caplog):
    row = {
        "scale_mol": "0.001",
        "startingmat_1_smiles": "CCO",
        "startingmat_1_eq": "excess",
    }
    with caplog.at_level(logging.WARNING):
        (component,) = _components(_reaction(row))
    assert (
        component.amount.unmeasured.details
        == "startingmat_1_eq 'excess' is not a number"
    )
    assert "scale_mol was dropped" in caplog.text


def test_lone_solvent_without_fraction_fills_the_reaction_volume():
    row = {
        "scale_mol": "0.001",
        "concentration_mol_l": "0.5",
        "solvent_1_smiles": "CO",
        "startingmat_1_smiles": "CCO",
        "startingmat_1_eq": "1",
    }
    solvent = _components(_reaction(row))[1]
    assert solvent.amount.volume.value == pytest.approx(2.0)


def test_solvents_without_fractions_are_unmeasured(caplog):
    row = {
        "scale_mol": "0.001",
        "concentration_mol_l": "0.5",
        "solvent_1_smiles": "CO",
        "solvent_2_smiles": "O",
    }
    with caplog.at_level(logging.WARNING):
        components = _components(_reaction(row))
    assert all(c.amount.HasField("unmeasured") for c in components)
    assert "share the reaction volume in unknown proportions" in caplog.text
    assert "concentration_mol_l was dropped" in caplog.text


def test_solvent_fraction_without_concentration_is_kept_in_details():
    row = {"scale_mol": "0.001", "solvent_1_smiles": "CO", "solvent_1_fraction": "1"}
    (solvent,) = _components(_reaction(row))
    assert solvent.amount.unmeasured.details == (
        "volume fraction 1; reaction volume not reported"
    )


def test_solvent_fractions_that_do_not_sum_to_one_are_reported(caplog):
    row = {
        "scale_mol": "0.001",
        "concentration_mol_l": "1",
        "solvent_1_smiles": "CO",
        "solvent_1_fraction": "0.6",
        "solvent_2_smiles": "O",
        "solvent_2_fraction": "0.6",
    }
    with caplog.at_level(logging.WARNING):
        volumes = [c.amount.volume.value for c in _components(_reaction(row))]
    assert volumes == [pytest.approx(0.6), pytest.approx(0.6)]
    assert "Solvent fractions do not sum to 1" in caplog.text


def test_zero_scale_is_ignored(caplog):
    row = {"scale_mol": "0", "startingmat_1_smiles": "CCO", "startingmat_1_eq": "1"}
    with caplog.at_level(logging.WARNING):
        (component,) = _components(_reaction(row))
    assert component.amount.HasField("unmeasured")
    assert "scale_mol '0' is not a positive number" in caplog.text


@pytest.mark.parametrize(
    ("text", "identifier_type", "value", "message"),
    [
        ("7732-18-5", _Identifier.CAS_NUMBER, "7732-18-5", None),
        ("91247-08-04", _Identifier.CAS_NUMBER, "91247-08-4", "padded check digit"),
        ("06.05.6493", _Identifier.NAME, "06.05.6493", "is not a valid CAS number"),
        ("7732-18-6", _Identifier.NAME, "7732-18-6", "is not a valid CAS number"),
    ],
)
def test_cas_numbers(caplog, text, identifier_type, value, message):
    with caplog.at_level(logging.WARNING):
        (component,) = _components(_reaction({"rxn_id": "a", "reagent_1_cas": text}))
    assert [(i.type, i.value) for i in component.identifiers] == [
        (identifier_type, value)
    ]
    if message is None:
        assert not caplog.text
    else:
        assert message in caplog.text


def test_ligands_and_additives_are_reagents(caplog):
    row = {
        "ligand_1_smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        "additive_1_smiles": "OC(=O)C(F)(F)F",
        "standard_1_smiles": "c1ccccc1",
    }
    with caplog.at_level(logging.WARNING):
        components = _components(_reaction(row))
    assert [c.reaction_role for c in components] == [
        _Role.REAGENT,
        _Role.REAGENT,
        _Role.INTERNAL_STANDARD,
    ]
    assert "ORD has no ligand or additive role" in caplog.text


def test_columns_outside_surf_are_reported(caplog):
    row = {
        "rxn_id": "a",
        "plate_well": "A1",
        "product_1_smiles": "CCO",
        "product_1_ee": "98",
        "reagent_1_smiles": "O",
        "reagent_1_fraction": "1",
        "solvent_1_smiles": "CO",
        "solvent_1_eq": "3",
    }
    with caplog.at_level(logging.WARNING):
        reaction = _reaction(row)
    assert (
        "Columns that SURF does not define were dropped: plate_well, product_1_ee, "
        "reagent_1_fraction, solvent_1_eq"
    ) in caplog.text
    assert len(_components(reaction)) == 2
    assert not reaction.outcomes[0].products[0].measurements


def test_component_without_identifiers_is_dropped(caplog):
    row = {"scale_mol": "0.001", "catalyst_1_eq": "0.1", "product_1_yield": "50"}
    with caplog.at_level(logging.WARNING):
        reaction = _reaction(row)
    assert not reaction.inputs
    assert not reaction.outcomes
    assert "catalyst_1 has values but no SMILES" in caplog.text
    assert "product_1 has values but no SMILES" in caplog.text


@pytest.mark.parametrize(
    ("yield_type", "analysis_type"),
    [
        ("GC", _Analysis.GC),
        ("lcms", _Analysis.LCMS),
        ("NMR_1H", _Analysis.NMR_1H),
        ("1H NMR", _Analysis.NMR_1H),
        ("13C NMR", _Analysis.NMR_13C),
        ("19F NMR", _Analysis.NMR_OTHER),
        ("NMR", _Analysis.NMR_OTHER),
        ("HPLC", _Analysis.LC),
        ("isolated", _Analysis.WEIGHT),
        ("by weight after chromatography", _Analysis.CUSTOM),
    ],
)
def test_yield_types(yield_type, analysis_type):
    row = {"product_1_smiles": "CCO", "product_1_yield": "40"}
    outcome = _reaction(row | {"product_1_yieldtype": yield_type}).outcomes[0]
    (measurement,) = outcome.products[0].measurements
    analysis = outcome.analyses[measurement.analysis_key]
    assert (analysis.type, analysis.details) == (analysis_type, yield_type)


@pytest.mark.parametrize("yield_type", ["UNKNOWN", "unspecified"])
def test_unknown_yield_type_has_no_analysis(yield_type):
    row = {"product_1_smiles": "CCO", "product_1_yield": "40"}
    outcome = _reaction(row | {"product_1_yieldtype": yield_type}).outcomes[0]
    (measurement,) = outcome.products[0].measurements
    assert not measurement.analysis_key
    assert not outcome.analyses


def test_conversion_yield_type_is_reported(caplog):
    row = {
        "product_1_smiles": "CCO",
        "product_1_yield": "40",
        "product_1_yieldtype": "conversion",
    }
    with caplog.at_level(logging.WARNING):
        _reaction(row)
    assert "A yieldtype naming conversion is recorded as a YIELD" in caplog.text


def test_yield_text_is_kept_in_details(caplog):
    row = {"product_1_smiles": "CCO", "product_1_yield": "trace"}
    with caplog.at_level(logging.WARNING):
        (measurement,) = _reaction(row).outcomes[0].products[0].measurements
    assert not measurement.HasField("percentage")
    assert measurement.details == "yield trace"
    assert "product_1_yield 'trace' is not a number" in caplog.text


def test_yield_with_percent_sign():
    row = {"product_1_smiles": "CCO", "product_1_yield": "45%"}
    (measurement,) = _reaction(row).outcomes[0].products[0].measurements
    assert measurement.percentage.value == 45


def test_yield_type_without_yield_is_reported(caplog):
    row = {"product_1_smiles": "CCO", "product_1_yieldtype": "GC"}
    with caplog.at_level(logging.WARNING):
        outcome = _reaction(row).outcomes[0]
    assert not outcome.products[0].measurements
    assert "product_1_yieldtype without a yield was dropped" in caplog.text


def test_yields_as_fractions(caplog):
    rows = [
        {"rxn_id": "a", "product_1_smiles": "CCO", "product_1_yield": "0.42"},
        {"rxn_id": "b", "product_1_smiles": "CCO", "product_1_yield": "1.05"},
    ]
    with caplog.at_level(logging.WARNING):
        dataset = _read(_surf(*rows), yields_as_fractions=True)
    values = [
        r.outcomes[0].products[0].measurements[0].percentage.value
        for r in dataset.reactions
    ]
    assert values == [pytest.approx(42), pytest.approx(105)]
    assert not caplog.text


def test_fraction_looking_yields_are_reported(caplog):
    row = {"product_1_smiles": "CCO", "product_1_yield": "0.42"}
    with caplog.at_level(logging.WARNING):
        reaction = _reaction(row)
    assert reaction.outcomes[0].products[0].measurements[0].percentage.value == (
        pytest.approx(0.42)
    )
    assert "No yield exceeds 3" in caplog.text


def test_percent_looking_yields_read_as_fractions_are_reported(caplog):
    row = {"product_1_smiles": "CCO", "product_1_yield": "42"}
    with caplog.at_level(logging.WARNING):
        _reaction(row, yields_as_fractions=True)
    assert "Yields were read as fractions of 1, but one is 42." in caplog.text


def test_nmr_without_a_nucleus():
    row = {"product_1_smiles": "CCO", "product_1_nmr": "NMR (CDCl3) δ 1.2"}
    outcome = _reaction(row).outcomes[0]
    assert outcome.analyses["product_1_nmr"].type == _Analysis.NMR_OTHER


# ---------------------------------------------------------------------------
# ORD -> SURF
# ---------------------------------------------------------------------------


def _round_trip(*rows: dict[str, str]) -> surf.SurfTable:
    """Reads SURF rows and converts the dataset back to a table."""
    return surf.dataset_to_surf(_read(_surf(*rows), created_date="2024-01-15"))


def test_round_trip_keeps_every_template_cell():
    table = _round_trip(TEMPLATE_ROW)
    (row,) = table.rows
    assert row == TEMPLATE_ROW
    assert table.dropped == {"provenance.record_created.time.value": 1}


def test_columns_follow_surf_order():
    table = _round_trip(TEMPLATE_ROW)
    assert table.columns == [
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
        "catalyst_1_cas",
        "catalyst_1_eq",
        "catalyst_1_smiles",
        "reagent_1_cas",
        "reagent_1_eq",
        "reagent_1_smiles",
        "solvent_1_cas",
        "solvent_1_fraction",
        "solvent_1_smiles",
        "solvent_2_cas",
        "solvent_2_fraction",
        "solvent_2_smiles",
        "startingmat_1_cas",
        "startingmat_1_eq",
        "startingmat_1_smiles",
        "startingmat_2_eq",
        "startingmat_2_lot",
        "startingmat_2_name",
        "startingmat_2_smiles",
        "product_1_cas",
        "product_1_ms",
        "product_1_nmr",
        "product_1_smiles",
        "product_1_yield",
        "product_1_yieldtype",
        "provenance",
        "comment",
        "procedure",
    ]


def test_template_columns_are_always_written():
    table = surf.dataset_to_surf(
        dataset_pb2.Dataset(reactions=[reaction_pb2.Reaction(reaction_id="r1")])
    )
    assert table.columns == [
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
    ]
    assert table.rows == [{"rxn_id": "r1"}]
    assert not table.dropped


def test_round_trip_of_unparsed_and_normalized_cells():
    row = {
        "rxn_id": "a",
        "temperature_deg_c": "25-100",
        "atmosphere": "ar",
        "stirring_shaking": "UNSPECIFIED",
        "time_h": "overnight",
        "product_1_smiles": "CCO",
        "product_1_yield": "40",
        "product_1_yieldtype": "UNKNOWN",
    }
    table = _round_trip(row)
    assert table.rows == [
        {
            "rxn_id": "a",
            "temperature_deg_c": "62.5",
            "atmosphere": "ARGON",
            "product_1_smiles": "CCO",
            "product_1_yield": "40",
        }
    ]
    assert table.dropped == {
        "conditions.details": 1,
        "conditions.temperature.setpoint.precision": 1,
        "provenance.record_created.time.value": 1,
    }


def _ord_reaction() -> reaction_pb2.Reaction:
    """Returns a reaction with fields both inside and outside SURF."""
    reaction = reaction_pb2.Reaction(reaction_id="ord-1")
    reaction.identifiers.add(
        type=reaction_pb2.ReactionIdentifier.REACTION_SMILES, value="CCO>>CC=O"
    )
    inputs = reaction.inputs["substrate"]
    inputs.addition_order = 1
    substrate = inputs.components.add(reaction_role=_Role.REACTANT, is_limiting=True)
    substrate.identifiers.add(type=_Identifier.SMILES, value="CCO")
    substrate.amount.moles.CopyFrom(
        reaction_pb2.Moles(value=2, units=reaction_pb2.Moles.MILLIMOLE)
    )
    excess = inputs.components.add(reaction_role=_Role.REACTANT)
    excess.identifiers.add(type=_Identifier.NAME, value="excess reactant")
    excess.amount.moles.CopyFrom(
        reaction_pb2.Moles(value=1, units=reaction_pb2.Moles.MILLIMOLE)
    )
    reagent = reaction.inputs["oxidant"].components.add(reaction_role=_Role.REAGENT)
    reagent.identifiers.add(type=_Identifier.NAME, value="Dess-Martin periodinane")
    reagent.amount.mass.CopyFrom(
        reaction_pb2.Mass(value=850, units=reaction_pb2.Mass.MILLIGRAM)
    )
    solvent = reaction.inputs["solvent"].components.add(reaction_role=_Role.SOLVENT)
    solvent.identifiers.add(
        type=_Identifier.MOLBLOCK, value=Chem.MolToMolBlock(Chem.MolFromSmiles("ClCCl"))
    )
    solvent.amount.volume.CopyFrom(
        reaction_pb2.Volume(value=10, units=reaction_pb2.Volume.MILLILITER)
    )
    reaction.setup.vessel.type = reaction_pb2.Vessel.ROUND_BOTTOM_FLASK
    reaction.conditions.temperature.setpoint.CopyFrom(
        reaction_pb2.Temperature(value=212, units=reaction_pb2.Temperature.FAHRENHEIT)
    )
    reaction.workups.add(type=reaction_pb2.ReactionWorkup.CONCENTRATION)
    for minutes in (90, 180):
        outcome = reaction.outcomes.add()
        outcome.reaction_time.CopyFrom(
            reaction_pb2.Time(value=minutes, units=reaction_pb2.Time.MINUTE)
        )
        product = outcome.products.add(reaction_role=_Role.PRODUCT)
        product.identifiers.add(type=_Identifier.SMILES, value="CC=O")
        product.measurements.add(
            type=reaction_pb2.ProductMeasurement.YIELD,
            analysis_key="gc",
            percentage=reaction_pb2.Percentage(value=75, precision=2),
        )
        product.measurements.add(
            type=reaction_pb2.ProductMeasurement.PURITY,
            analysis_key="gc",
            percentage=reaction_pb2.Percentage(value=99),
        )
        side = outcome.products.add(reaction_role=_Role.SIDE_PRODUCT)
        side.identifiers.add(type=_Identifier.SMILES, value="CC(=O)O")
        outcome.analyses["gc"].type = _Analysis.GC
    reaction.provenance.experimenter.name = "Grace Hopper"
    reaction.provenance.doi = "10.1000/xyz"
    reaction.provenance.patent = "US 1234567"
    return reaction


def test_dataset_fields_are_reported(caplog):
    dataset = dataset_pb2.Dataset(
        name="Borylation", description="Screen", reactions=[_ord_reaction()]
    )
    with caplog.at_level(logging.WARNING):
        surf.dataset_to_surf(dataset)
    assert "Dataset fields, which were dropped: name, description" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[_ord_reaction()]))
    assert "Dataset fields" not in caplog.text


def test_export_of_fields_outside_surf():
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[_ord_reaction()]))
    (row,) = table.rows
    assert row == {
        "rxn_id": "ord-1",
        "source_id": "10.1000/xyz",
        "source_type": "publication",
        "temperature_deg_c": "100",
        "time_h": "1.5",
        # is_limiting picks the 2 mmol substrate over the 1 mmol reactant.
        "scale_mol": "0.002",
        "concentration_mol_l": "0.2",
        "startingmat_1_smiles": "CCO",
        "startingmat_1_eq": "1",
        "startingmat_2_name": "excess reactant",
        "startingmat_2_eq": "0.5",
        "reagent_1_name": "Dess-Martin periodinane",
        "solvent_1_smiles": "ClCCl",
        "solvent_1_fraction": "1",
        "product_1_smiles": "CC=O",
        "product_1_yield": "75",
        "product_1_yieldtype": "GC",
        "product_2_smiles": "CC(=O)O",
    }
    assert table.dropped == {
        "identifiers.type": 1,
        "identifiers.value": 1,
        "inputs.addition_order": 1,
        "inputs.components.amount.mass.units": 1,
        "inputs.components.amount.mass.value": 1,
        # The solvent's MolBlock is written as SMILES and reads back as one.
        "inputs.components.identifiers.type": 1,
        "inputs.components.identifiers.value": 1,
        "inputs.components.is_limiting": 1,
        "outcomes.analyses.type": 1,
        "outcomes.products.measurements.analysis_key": 1,
        "outcomes.products.measurements.percentage.value": 1,
        "outcomes.products.measurements.type": 1,
        "outcomes.products.measurements.percentage.precision": 1,
        "outcomes.products.identifiers.type": 1,
        "outcomes.products.identifiers.value": 1,
        "outcomes.products.reaction_role": 1,
        "outcomes.reaction_time.units": 1,
        "outcomes.reaction_time.value": 1,
        "provenance.experimenter.name": 1,
        "provenance.patent": 1,
        "setup.vessel.type": 1,
        "workups.type": 1,
    }


def test_scale_is_the_smallest_reactant_without_a_limiting_one():
    reaction = _ord_reaction()
    reaction.inputs["substrate"].components[0].ClearField("is_limiting")
    (row,) = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction])).rows
    assert (row["scale_mol"], row["startingmat_1_eq"], row["startingmat_2_eq"]) == (
        "0.001",
        "2",
        "1",
    )


def test_equivalents_need_a_reactant_in_moles():
    reaction = reaction_pb2.Reaction()
    reagent = reaction.inputs["a"].components.add(reaction_role=_Role.REAGENT)
    reagent.identifiers.add(type=_Identifier.SMILES, value="O")
    reagent.amount.moles.CopyFrom(
        reaction_pb2.Moles(value=1, units=reaction_pb2.Moles.MOLE)
    )
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    assert "scale_mol" not in table.rows[0]
    assert "reagent_1_eq" not in table.rows[0]
    assert table.dropped["inputs.components.amount.moles.value"] == 1


def test_solvent_volume_without_a_concentration_is_reported():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    reactant = reaction.inputs["a"].components.add(reaction_role=_Role.REACTANT)
    reactant.identifiers.add(type=_Identifier.SMILES, value="CCO")
    reactant.amount.mass.CopyFrom(
        reaction_pb2.Mass(value=46, units=reaction_pb2.Mass.MILLIGRAM)
    )
    solvent = reaction.inputs["a"].components.add(reaction_role=_Role.SOLVENT)
    solvent.identifiers.add(type=_Identifier.SMILES, value="O")
    solvent.amount.volume.CopyFrom(
        reaction_pb2.Volume(value=10, units=reaction_pb2.Volume.MILLILITER)
    )
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    (row,) = table.rows
    assert row["solvent_1_fraction"] == "1"
    assert "concentration_mol_l" not in row
    assert table.dropped == {
        "inputs.components.amount.mass.units": 1,
        "inputs.components.amount.mass.value": 1,
        "inputs.components.amount.volume.units": 1,
        "inputs.components.amount.volume.value": 1,
    }


def test_amount_precision_is_reported():
    reaction = _ord_reaction()
    reaction.inputs["substrate"].components[0].amount.moles.precision = 0.1
    reaction.inputs["solvent"].components[0].amount.volume.precision = 0.5
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    assert table.dropped["inputs.components.amount.moles.precision"] == 1
    assert table.dropped["inputs.components.amount.volume.precision"] == 1
    assert "inputs.components.amount.moles.value" not in table.dropped
    assert "inputs.components.amount.volume.value" not in table.dropped


def _measured_reaction(
    measurement_type: int, analysis: reaction_pb2.Analysis
) -> reaction_pb2.Reaction:
    """Returns a reaction whose one product has one measurement citing ``analysis``."""
    reaction = reaction_pb2.Reaction(reaction_id="r")
    outcome = reaction.outcomes.add()
    product = outcome.products.add()
    product.identifiers.add(type=_Identifier.SMILES, value="CC=O")
    measurement = product.measurements.add(type=measurement_type, analysis_key="a")
    if measurement_type == reaction_pb2.ProductMeasurement.YIELD:
        measurement.percentage.value = 75
    outcome.analyses["a"].CopyFrom(analysis)
    return reaction


@pytest.mark.parametrize(
    ("analysis", "yield_type", "dropped"),
    [
        # Details that read back as the same analysis are written as they are.
        (_Analysis(type=_Analysis.LC, details="HPLC"), "HPLC", {}),
        (_Analysis(type=_Analysis.CUSTOM, details="mass balance"), "mass balance", {}),
        (
            _Analysis(type=_Analysis.WEIGHT, is_of_isolated_species=True),
            "isolated",
            {},
        ),
        (_Analysis(type=_Analysis.WEIGHT), "WEIGHT", {}),
        # Details describing the method's settings would read back as CUSTOM.
        (
            _Analysis(type=_Analysis.LC, details="C18 column, water/MeCN gradient"),
            "LC",
            {"outcomes.analyses.details": 1},
        ),
        (
            _Analysis(type=_Analysis.LC, is_of_isolated_species=True),
            "LC",
            {"outcomes.analyses.is_of_isolated_species": 1},
        ),
        # Import makes no analysis for "unknown".
        (
            _Analysis(type=_Analysis.CUSTOM, details="unknown"),
            None,
            {
                "outcomes.analyses.details": 1,
                "outcomes.analyses.type": 1,
                "outcomes.products.measurements.analysis_key": 1,
            },
        ),
        # No text reads back as a CUSTOM type without details, or as UNSPECIFIED.
        (
            _Analysis(type=_Analysis.CUSTOM),
            None,
            {
                "outcomes.analyses.type": 1,
                "outcomes.products.measurements.analysis_key": 1,
            },
        ),
        (
            _Analysis(details="HPLC"),
            None,
            {
                "outcomes.analyses.details": 1,
                "outcomes.products.measurements.analysis_key": 1,
            },
        ),
    ],
)
def test_yield_type_export_keeps_the_analysis_type(analysis, yield_type, dropped):
    reaction = _measured_reaction(reaction_pb2.ProductMeasurement.YIELD, analysis)
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    (row,) = table.rows
    assert row.get("product_1_yieldtype") == yield_type
    assert table.dropped == dropped
    if yield_type is not None:
        restored = _reaction(row).outcomes[0].analyses["product_1_yield"]
        assert restored.type == analysis.type
        if "outcomes.analyses.is_of_isolated_species" not in dropped:
            assert restored.is_of_isolated_species == analysis.is_of_isolated_species


@pytest.mark.parametrize(
    ("analysis", "column", "dropped"),
    [
        (_Analysis(type=_Analysis.HRMS, details="HRMS found 45.0335"), "ms", {}),
        (
            _Analysis(
                type=_Analysis.HRMS,
                details="HRMS found 45.0335",
                is_of_isolated_species=True,
            ),
            "ms",
            {"outcomes.analyses.is_of_isolated_species": 1},
        ),
        (
            _Analysis(type=_Analysis.MSMS, details="m/z 45.0"),
            "ms",
            {"outcomes.analyses.type": 1},
        ),
        (_Analysis(type=_Analysis.NMR_1H, details="1H NMR δ 9.79 (q)"), "nmr", {}),
    ],
)
def test_identity_export_reports_what_the_text_cannot_carry(analysis, column, dropped):
    reaction = _measured_reaction(reaction_pb2.ProductMeasurement.IDENTITY, analysis)
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    (row,) = table.rows
    assert row[f"product_1_{column}"] == analysis.details
    assert table.dropped == dropped


def test_export_reports_a_reaction_without_an_id(caplog):
    with caplog.at_level(logging.WARNING):
        table = surf.dataset_to_surf(
            dataset_pb2.Dataset(reactions=[reaction_pb2.Reaction()])
        )
    assert table.rows == [{}]
    assert "Reaction has no reaction_id or submitted ID" in caplog.text


def test_submitted_id_wins_over_reaction_id():
    reaction = reaction_pb2.Reaction(reaction_id="ord-abc")
    reaction.identifiers.add(
        type=reaction_pb2.ReactionIdentifier.CUSTOM,
        details=updates.SUBMITTED_REACTION_ID_DETAILS,
        value="mine-1",
    )
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    assert table.rows == [{"rxn_id": "mine-1"}]
    assert table.dropped == {"reaction_id": 1}


def test_custom_conditions_and_record_details_are_written():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    reaction.conditions.pressure.atmosphere.CopyFrom(
        _Atmosphere(type=_Atmosphere.CUSTOM, details="inert")
    )
    reaction.conditions.stirring.CopyFrom(
        reaction_pb2.StirringConditions(
            type=reaction_pb2.StirringConditions.CUSTOM, details="st_"
        )
    )
    reaction.provenance.record_created.details = "Roche"
    reaction.observations.add(comment="yellow")
    reaction.observations.add(comment="then brown")
    table = surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))
    assert table.rows == [
        {
            "rxn_id": "r",
            "atmosphere": "inert",
            "stirring_shaking": "st_",
            "provenance": "Roche",
            "comment": "yellow; then brown",
        }
    ]
    assert not table.dropped


def test_write_surf_reads_back(tmp_path):
    row = TEMPLATE_ROW | {"procedure": "Line one.\tTabbed.\nLine two."}
    dataset = _read(_surf(row))
    path = tmp_path / "out.tsv"
    dropped = surf.write_surf(dataset, path)
    assert not dropped
    assert surf.read_surf(path) == dataset


def test_write_surf_keeps_the_previous_file_when_a_write_fails(
    tmp_path, fail_writes_partway
):
    dataset = _read(_surf(TEMPLATE_ROW))
    path = tmp_path / "out.tsv"
    path.write_text("previous", encoding="utf-8")
    fail_writes_partway()
    with pytest.raises(OSError, match=r"^disk full$"):
        surf.write_surf(dataset, path)
    assert path.read_text(encoding="utf-8") == "previous"
    assert list(tmp_path.iterdir()) == [path]


def _export(reaction: reaction_pb2.Reaction) -> surf.SurfTable:
    """Exports one reaction."""
    return surf.dataset_to_surf(dataset_pb2.Dataset(reactions=[reaction]))


def test_compounds_without_a_surf_identifier_are_skipped():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    inputs = reaction.inputs["a"]
    substrate = inputs.components.add(reaction_role=_Role.REACTANT, is_limiting=True)
    substrate.identifiers.add(type=_Identifier.SMILES, value="CCO")
    substrate.amount.moles.CopyFrom(
        reaction_pb2.Moles(value=1, units=reaction_pb2.Moles.MILLIMOLE)
    )
    enzyme = inputs.components.add(reaction_role=_Role.CATALYST)
    enzyme.identifiers.add(type=_Identifier.UNIPROT_ID, value="P00330")
    enzyme.amount.moles.CopyFrom(
        reaction_pb2.Moles(value=0.01, units=reaction_pb2.Moles.MILLIMOLE)
    )
    outcome = reaction.outcomes.add()
    product = outcome.products.add(reaction_role=_Role.PRODUCT)
    product.identifiers.add(type=_Identifier.UNIPROT_ID, value="P00330")
    product.measurements.add(
        type=reaction_pb2.ProductMeasurement.YIELD,
        percentage=reaction_pb2.Percentage(value=50),
    )
    table = _export(reaction)
    (row,) = table.rows
    assert row == {
        "rxn_id": "r",
        "scale_mol": "0.001",
        "startingmat_1_smiles": "CCO",
        "startingmat_1_eq": "1",
    }
    assert table.dropped == {
        "inputs.components.amount.moles.units": 1,
        "inputs.components.amount.moles.value": 1,
        "inputs.components.identifiers.type": 1,
        "inputs.components.identifiers.value": 1,
        "inputs.components.is_limiting": 1,
        "inputs.components.reaction_role": 1,
        "outcomes.products.identifiers.type": 1,
        "outcomes.products.identifiers.value": 1,
        "outcomes.products.measurements.percentage.value": 1,
        "outcomes.products.measurements.type": 1,
        "outcomes.products.reaction_role": 1,
    }


@pytest.mark.parametrize(
    ("person", "details", "cell", "dropped"),
    [
        (
            reaction_pb2.Person(
                name="Ada Lovelace",
                email="ada@example.com",
                orcid="0000-0002-1825-0097",
                organization="Analytical Engines",
            ),
            "",
            "Ada Lovelace ada@example.com 0000-0002-1825-0097 Analytical Engines",
            {},
        ),
        # Import keeps only the iD of an ORCID URL.
        (
            reaction_pb2.Person(
                email="ada@example.com",
                orcid="https://orcid.org/0000-0002-1825-0097",
            ),
            "",
            "ada@example.com https://orcid.org/0000-0002-1825-0097",
            {"provenance.record_created.person.orcid": 1},
        ),
        # Import has no username; a name it would read back is not invented.
        (
            reaction_pb2.Person(username="ada", email="ada@example.com"),
            "",
            "ada@example.com",
            {"provenance.record_created.person.username": 1},
        ),
        # Without an email address the cell reads back as details.
        (
            reaction_pb2.Person(name="Ada Lovelace", organization="Analytical Engines"),
            "",
            "Ada Lovelace Analytical Engines",
            {
                "provenance.record_created.person.name": 1,
                "provenance.record_created.person.organization": 1,
            },
        ),
        (
            reaction_pb2.Person(name="Ada Lovelace"),
            "Roche",
            "Roche",
            {
                "provenance.record_created.person.name": 1,
            },
        ),
        # Details with an email address read back as a person.
        (
            reaction_pb2.Person(),
            "Ada ada@example.com",
            "Ada ada@example.com",
            {"provenance.record_created.details": 1},
        ),
    ],
)
def test_record_creator_fields_clear_only_when_read_back(
    person, details, cell, dropped
):
    reaction = reaction_pb2.Reaction(reaction_id="r")
    reaction.provenance.record_created.person.CopyFrom(person)
    reaction.provenance.record_created.details = details
    table = _export(reaction)
    assert table.rows[0]["provenance"] == cell
    assert table.dropped == dropped


def test_text_that_reads_back_as_missing_is_not_written():
    reaction = reaction_pb2.Reaction(reaction_id="ord-1")
    reaction.identifiers.add(
        type=reaction_pb2.ReactionIdentifier.CUSTOM,
        details=updates.SUBMITTED_REACTION_ID_DETAILS,
        value="NA",
    )
    component = reaction.inputs["a"].components.add(reaction_role=_Role.REAGENT)
    component.identifiers.add(type=_Identifier.SMILES, value="O")
    component.identifiers.add(type=_Identifier.NAME, value="null")
    component.source.lot = "N/A"
    reaction.notes.procedure_details = "  None  "
    reaction.observations.add(comment="nan")
    reaction.provenance.experiment_start.value = "NA"
    table = _export(reaction)
    (row,) = table.rows
    assert row == {"rxn_id": "ord-1", "reagent_1_smiles": "O"}
    assert table.dropped == {
        "identifiers.details": 1,
        "identifiers.type": 1,
        "identifiers.value": 1,
        "inputs.components.identifiers.type": 1,
        "inputs.components.identifiers.value": 1,
        "inputs.components.source.lot": 1,
        "notes.procedure_details": 1,
        "observations.comment": 1,
        "provenance.experiment_start.value": 1,
    }


def test_cells_that_read_back_as_another_field_are_reported():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    # Import reads these as ARGON and as no stirring.
    reaction.conditions.pressure.atmosphere.CopyFrom(
        _Atmosphere(type=_Atmosphere.CUSTOM, details="argon")
    )
    reaction.conditions.stirring.CopyFrom(
        reaction_pb2.StirringConditions(
            type=reaction_pb2.StirringConditions.CUSTOM, details="unknown"
        )
    )
    # Import reads a URL holding a DOI as the DOI.
    reaction.provenance.publication_url = "https://doi.org/10.1000/xyz"
    component = reaction.inputs["a"].components.add(reaction_role=_Role.REAGENT)
    component.identifiers.add(type=_Identifier.SMILES, value="O")
    # Import reads a CAS number with a wrong check digit as a name.
    component.identifiers.add(type=_Identifier.CAS_NUMBER, value="7732-18-4")
    # An IUPAC name is written, and reads back as a NAME.
    component.identifiers.add(type=_Identifier.IUPAC_NAME, value="oxidane")
    reaction.conditions.temperature.setpoint.CopyFrom(
        reaction_pb2.Temperature(
            value=float("nan"), units=reaction_pb2.Temperature.CELSIUS
        )
    )
    table = _export(reaction)
    (row,) = table.rows
    assert row == {"rxn_id": "r", "reagent_1_smiles": "O", "reagent_1_name": "oxidane"}
    assert table.dropped == {
        "conditions.pressure.atmosphere.details": 1,
        "conditions.pressure.atmosphere.type": 1,
        "conditions.stirring.details": 1,
        "conditions.stirring.type": 1,
        "conditions.temperature.setpoint.units": 1,
        "conditions.temperature.setpoint.value": 1,
        "inputs.components.identifiers.type": 1,
        "inputs.components.identifiers.value": 1,
        "provenance.publication_url": 1,
    }


def test_metadata_cells_need_to_read_back_as_the_same_entry():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    metadata = reaction.provenance.reaction_metadata
    metadata["source_type"].CopyFrom(
        reaction_pb2.Data(string_value="publication", description="SURF source_type")
    )
    # Import would read this source_id as a DOI.
    metadata["source_id"].CopyFrom(reaction_pb2.Data(string_value="10.1000/abc"))
    # Import writes its own description and no float.
    metadata["rxn_tech"].CopyFrom(
        reaction_pb2.Data(string_value="flow", description="reactor type")
    )
    table = _export(reaction)
    assert table.rows == [{"rxn_id": "r", "source_type": "publication"}]
    assert table.dropped == {
        "provenance.reaction_metadata.description": 1,
        "provenance.reaction_metadata.string_value": 1,
    }


def test_negative_yield_is_not_written():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    product = reaction.outcomes.add().products.add()
    product.identifiers.add(type=_Identifier.SMILES, value="O")
    product.measurements.add(
        type=reaction_pb2.ProductMeasurement.YIELD,
        percentage=reaction_pb2.Percentage(value=-5),
    )
    table = _export(reaction)
    assert table.rows == [{"rxn_id": "r", "product_1_smiles": "O"}]
    assert table.dropped == {
        "outcomes.products.measurements.percentage.value": 1,
        "outcomes.products.measurements.type": 1,
    }


def test_iupac_name_is_written_and_its_type_reported():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    component = reaction.inputs["a"].components.add(reaction_role=_Role.SOLVENT)
    component.identifiers.add(type=_Identifier.IUPAC_NAME, value="oxidane")
    table = _export(reaction)
    assert table.rows == [{"rxn_id": "r", "solvent_1_name": "oxidane"}]
    assert table.dropped == {"inputs.components.identifiers.type": 1}


def test_reaction_name_alone_is_not_written_as_its_type():
    reaction = reaction_pb2.Reaction(reaction_id="r")
    reaction.identifiers.add(
        type=reaction_pb2.ReactionIdentifier.REACTION_TYPE,
        details="SURF rxn_name",
        value="Miyaura borylation",
    )
    table = _export(reaction)
    assert table.rows == [{"rxn_id": "r", "rxn_name": "Miyaura borylation"}]
    assert not table.dropped

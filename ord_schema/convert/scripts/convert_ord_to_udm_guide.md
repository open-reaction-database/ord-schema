# ORD → UDM Converter: User Guide

`convert_ord_to_udm.py` writes an ORD `Dataset` as a UDM (Unified Data Model) v6.0.0 XML file. It is the reverse of [`convert_udm_to_ord.py`](convert_udm_to_ord_guide.md): each `Reaction` becomes one UDM `REACTION` with one `VARIATION`, and every field that `convert_udm_to_ord` would not give back from the file is reported after the export.

UDM is a [Pistoia Alliance](https://github.com/PistoiaAlliance/UDM) format. The output follows the element order, unit spellings, and patterns of the UDM 6.0.0 schema. To check a file, download `udm_6_0_0.xsd` and the schemas it includes from that repository and run:

```bash
xmllint --noout --schema udm_6_0_0.xsd dataset.xml
```

---

## Usage

```bash
uv run python -m ord_schema.convert.scripts.convert_ord_to_udm \
    --input dataset.pb.gz \
    --output dataset.xml
```

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | ORD Dataset: `.pb`, `.pb.gz`, `.pbtxt`, `.json`, or `.parquet` |
| `--output FILE` | `<input stem>.xml` | Output path for the UDM file |

The UDM schema requires at least one `REACTION` and one `MOLECULE`, so a dataset with no reactions, or with no compound UDM can hold, is an error.

---

## Mapping

The export reverses the [UDM → ORD mapping](udm_to_ord_mapping.md):

| ORD field | UDM element |
| --- | --- |
| `Dataset.name` | `LEGAL/TITLE` |
| `Dataset.description` of the form `UDM dataset DOI: <DOI>`, which import writes | `LEGAL/DOI`, when every reaction has a DOI of its own; import gives `LEGAL/DOI` to any reaction without one |
| `provenance.experimenter.organization`, when every reaction's experimenter has the same one | `LEGAL/PRODUCER` |
| `reaction_id` | `REACTION/@ID`, when it matches the UDM ID pattern (`[0-9A-Za-z\|+/=-]`, at most 40 characters) and no earlier reaction has it; otherwise `reaction-N` |
| `identifiers` | one `RXNSTRUCTURE`: `REACTION_SMILES` as `rsmiles`, else an RXN block as `rxn` (a `CUSTOM` identifier with details `rxn`, or an `RDFILE` holding one reaction), else `RINCHI` as `rinchi`, else `CUSTOM` with details `cdxml` as `cdxml` |
| `provenance.record_created.time` | `CREATION_DATE` |
| `provenance.record_modified[-1].time` | `MODIFICATION_DATE` |
| `provenance.experimenter.name`, `email` | `SCIENTIST/NAME`, `EMAIL` |
| `inputs[].components[]` with role `REACTANT`, `REAGENT`, `CATALYST`, or `SOLVENT` | a block of that role, in `addition_order`, then input name |
| `outcomes[0].products[]` | `PRODUCT` blocks |
| the first finite percentage `YIELD` of each product | `PRODUCT/YIELD` |
| a compound's structure | `MOLECULE/MOLSTRUCTURE`, format `molfile`: a `MOLBLOCK` identifier RDKit can read, as recorded, else a MolBlock RDKit draws from the compound's best structural identifier |
| a compound's `NAME`, else `IUPAC_NAME` | `MOLECULE/NAME` |
| a compound's `CAS_NUMBER` | `MOLECULE/CAS`, when it matches the UDM CAS pattern |
| `amount.moles` | `AMOUNT` |
| `amount.volume` | `VOLUME` |
| `amount.mass` | `SAMPLE_MASS`, on reactants only |
| `notes.procedure_details` | `CONDITIONS/PREPARATION` |
| `conditions.pressure.atmosphere.type` | `ATMOSPHERE`: `air`, `nitrogen`, `argon`, `oxygen`, `hydrogen`, `co`, `co2` |
| `conditions.ph` | `PH` |
| `setup.environment.type` | `CONDITION_GROUP/PREPARATION`: `fume hood`, `bench top`, `glove box`, `glove bag` |
| `conditions.pressure.setpoint` | `PRESSURE` |
| `conditions.reflux` | `REFLUX` |
| `conditions.temperature.setpoint` | `TEMPERATURE` |
| `outcomes[0].reaction_time` | `TIME` |
| `conditions.stirring.rate.rpm` | `STIRRING`, unit `rpm` |
| `observations[].comment` | `COMMENT` |
| `provenance.doi`, `provenance.patent` | `CITATION` elements with `DOI` / `PATENT_NUMBER`, cited by the variation |

Compounds and citations shared by several reactions are written once and referenced by ID. A value with a precision is written as `min` and `max` when import reads that range back as the same value and precision, and as `exact` otherwise. Numbers are written with the fewest digits that read back as the same single-precision value, without exponents, since UDM amounts are `xs:decimal`.

---

## What the file does not give back

Every field `convert_udm_to_ord` would not restore from the file is reported, with the number of reactions that held it:

```text
Reading the UDM file back with convert_udm_to_ord does not restore these fields:
  inputs (grouping): 12 of 12 reaction(s)
  inputs.components.identifiers.type: 12 of 12 reaction(s)
  setup.vessel.type: 12 of 12 reaction(s)
  ...
```

`dataset_to_udm` returns the same counts as `UdmDocument.dropped`. Repeated fields and map entries are named without an index or key. `inputs (grouping)` counts reactions whose inputs are anything but one input keyed `combined`. Dataset fields other than the name and a `LEGAL/DOI` description, such as `dataset_id`, are named in a separate warning.

Most of what the report lists falls into these groups:

- **Inputs.** Import puts every component into one input, `combined`, so the input names, their grouping, and input fields such as `addition_order` are lost. Components with other roles, such as `WORKUP` or `INTERNAL_STANDARD`, are not written.
- **Compound identifiers.** Import reads a readable `MOLSTRUCTURE` as one `MOLBLOCK` identifier, so every other structural identifier, such as a SMILES, is reported. A name or CAS number is written beside a structure for other readers, but import reads it back only when there is no structure; an `IUPAC_NAME` or CAS number read back that way becomes a `NAME`. A compound with no structure, name, or CAS number UDM can hold is not written, since import would drop it.
- **Amounts.** UDM gives only a `REACTANT` a `SAMPLE_MASS`, so the masses of other roles are reported. Precision has no place in an amount. UDM has no spelling for `KPSI`.
- **Reaction identifiers.** A `REACTION` holds one `RXNSTRUCTURE`, so only the first by the order above is written. Import does not read `REACTION/@ID`, so `reaction_id` is always reported.
- **Provenance.** UDM dates are `xs:date`: a value with a time of day is written as its date and reported, and one that does not start with a calendar date is not written. Only the last `record_modified` event is written. Import fills the scientist into `record_created.person`, so a record creator who is not the experimenter is reported, as is any username, ORCID iD, or organization other than a shared `LEGAL/PRODUCER`.
- **Outcomes.** Only the first outcome is written, with its products and each product's first yield. Analyses, other measurements, and other outcomes are reported.
- **Elements UDM 6.0.0 lacks.** Vessels, workups, flow, illumination, electrochemistry, temperature and pressure control, stirring methods, and `conditions.details` have no element. A stirring rate reads back as a `CUSTOM` method with details `<rpm> rpm`.
- **Text.** Import strips surrounding whitespace from every element but `MOLSTRUCTURE` and `RXNSTRUCTURE`, and XML 1.0 cannot hold some control characters. Text that would come back different is written when it can be, and reported. `CR` and `CRLF` line breaks come back as `LF`.
- **Words import reads as something else.** A procedure that is only an environment keyword, such as `glove box`, would read back as `setup.environment`, so it is not written. `CUSTOM` and `UNSPECIFIED` atmospheres and environments are not written.

---

## Round trips

A UDM file read by `convert_udm_to_ord` and written by `convert_ord_to_udm` reads back as the same `Dataset`. `convert_ord_to_udm_test.py` checks this on `testdata/sample_udm.xml` and on SURF's UDM exports in `testdata/surf/`. For other datasets, the tests check that every field the report leaves out comes back.

---

## Using the library

```python
from ord_schema.convert.scripts import convert_ord_to_udm

document = convert_ord_to_udm.dataset_to_udm(dataset)
print(document.dropped.most_common(5))
convert_ord_to_udm.write_udm(dataset, "dataset.xml")

document = convert_ord_to_udm.reactions_to_udm(reactions, title="Selected reactions")
```

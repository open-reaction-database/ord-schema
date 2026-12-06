# SURF ↔ ORD Converters: User Guide

SURF, the Simple User-Friendly Reaction Format, is a tab-separated table with one reaction per row. Its columns are of two kinds:

- Constant columns for identifiers, provenance, and conditions, such as `rxn_id`, `temperature_deg_c`, and `scale_mol`.
- Numbered columns for each component and product, such as `startingmat_1_smiles`, `solvent_2_fraction`, and `product_1_yield`.

Two scripts convert between SURF and ORD:

- `convert_surf_to_ord.py` reads a SURF file into an ORD `Dataset`.
- `convert_ord_to_surf.py` writes an ORD `Dataset` as a SURF file, and lists every field the file would not give back on import.

Both are thin wrappers over [`ord_schema/convert/surf.py`](../surf.py): `read_surf` / `surf_to_dataset` and `write_surf` / `dataset_to_surf`.

The format is described in Nippa et al., "Simple User-Friendly Reaction Format," *Mol. Inf.* 2025, 44, e202400361, <https://doi.org/10.1002/minf.202400361>. The column names and their conventions follow the reference implementation, [alexarnimueller/surf](https://github.com/alexarnimueller/surf), at release v1.0.0 (<https://doi.org/10.5281/zenodo.13969986>).

SURF also ships `surf2udm.py`, which exports SURF as UDM XML for [`convert_udm_to_ord.py`](convert_udm_to_ord_guide.md). Reading SURF directly skips that step and keeps more of the file; see [Comparison with the UDM route](#comparison-with-the-udm-route).

The reference implementation has its own `surf2ord.py` and `ord2surf.py`. These scripts are separate from them so that a SURF file and its UDM export read the same way: one `combined` input, amounts in mmol and mL, and the submitted reaction ID kept. They also fill no value the file lacks, such as today's date for `record_created.time`, and they report what they cannot map.

---

## SURF → ORD

```bash
uv run python -m ord_schema.convert.scripts.convert_surf_to_ord \
    --input reactions.tsv \
    --output reactions.pbtxt \
    --description "Minisci alkylations from the literature" \
    --person-name "Ada Lovelace" \
    --email ada@example.com \
    --created-date 2024-01-15
```

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | SURF file, tab-separated, UTF-8 with or without a byte-order mark |
| `--output FILE` | `<input stem>.pbtxt` | Output path; `.pbtxt` writes text proto, `.pb` binary |
| `--name TEXT` | input file stem | `Dataset.name` |
| `--description TEXT` | *(none)* | `Dataset.description`; ORD requires one, and SURF has none |
| `--username TEXT` | *(none)* | `record_created.person.username` on rows whose `provenance` cell names no one |
| `--person-name TEXT` | *(none)* | `record_created.person.name` on those rows. Distinct from `--name` |
| `--orcid TEXT` | *(none)* | `record_created.person.orcid` on those rows |
| `--email ADDRESS` | *(none)* | `record_created.person.email` on those rows; ORD requires an email |
| `--created-date TEXT` | *(none)* | `record_created.time` on every row, as a date or as a time with its UTC offset; SURF has no record creation time |
| `--yields-as-fractions` | off | Read yields as fractions of 1 and multiply them by 100 |
| `--no-validate` | off | Write the dataset without ORD validation |

A `provenance` cell that holds an email address wins over the depositor flags for its row. The flags and the cell are never merged into one `Person`.

Validation fails on a SURF file that has no provenance until you pass `--description`, `--created-date`, `--email`, and one of `--person-name`, `--username`, or `--orcid`. The error names the flags it is missing.

### Column mapping

Each row becomes one `Reaction`. Every input component goes in one input keyed `combined`, as in `convert_udm_to_ord`, because SURF records no addition order or grouping.

| SURF column | ORD field |
| --- | --- |
| `rxn_id` | `identifiers`: `CUSTOM`, details `SUBMITTED_REACTION_ID`, which ord-data submission keeps |
| `rxn_type`, `rxn_name` | `identifiers`: `REACTION_TYPE`, details `SURF rxn_type` / `SURF rxn_name` |
| `source_id` | `provenance.doi` for a DOI, `publication_url` for a URL, `patent` when `source_type` names a patent; otherwise `provenance.reaction_metadata["source_id"]` |
| `source_type`, `rxn_tech` | `provenance.reaction_metadata`, under the column name |
| `rxn_date` | `provenance.experiment_start` |
| `provenance` | `record_created.person`: name before the email address, the email, an ORCID iD anywhere in the cell, organization after the email |
| `temperature_deg_c` | `conditions.temperature.setpoint` in °C; a range such as `25-100` becomes its mean ± half-width; `rt` → `AMBIENT` control; `reflux` → `conditions.reflux` |
| `time_h` | `outcomes[0].reaction_time` in hours; a value with its own unit, such as `30 min`, keeps it |
| `atmosphere` | `conditions.pressure.atmosphere`: `AtmosphereType` names and formulas (`ar`, `N2`, `air`); other text → `CUSTOM` with details |
| `stirring_shaking` | `conditions.stirring`: `StirringMethodType` names, and `shaking` → `AGITATION`; other text → `CUSTOM` with details |
| `comment` | `observations[].comment` |
| `procedure` | `notes.procedure_details` |
| `startingmat_N_*` | `REACTANT` |
| `reagent_N_*`, `ligand_N_*`, `additive_N_*` | `REAGENT`; ORD has no ligand or additive role, and the reference implementation records both as reagents |
| `catalyst_N_*` | `CATALYST` |
| `solvent_N_*` | `SOLVENT` |
| `standard_N_*` | `INTERNAL_STANDARD` |
| `*_smiles`, `*_inchi`, `*_cas`, `*_name` | `identifiers` of type `SMILES`, `INCHI`, `CAS_NUMBER`, `NAME`, as written |
| `*_eq` | `amount.moles` = equivalents × `scale_mol`, in mmol |
| `solvent_N_fraction` | `amount.volume` = fraction × `scale_mol` / `concentration_mol_l`, in mL; a lone solvent without a fraction takes the whole volume |
| `*_lot` | `source.lot` |
| `product_N_*` | `outcomes[0].products`, role `PRODUCT` |
| `product_N_yield` | a `YIELD` measurement, as a percentage |
| `product_N_yieldtype` | the analysis `product_N_yield`: `isolated` → `WEIGHT` with `is_of_isolated_species`; `HPLC` → `LC`; an `AnalysisType` name → that type; NMR text → `NMR_1H`, `NMR_13C`, or `NMR_OTHER` by its leading nucleus; other text → `CUSTOM`. The text itself is kept in the analysis details |
| `product_N_nmr`, `product_N_ms` | an `IDENTITY` measurement and the analysis `product_N_nmr` / `product_N_ms`, whose details hold the text |

Empty cells are missing values, and so are the strings `pandas.read_csv` reads as missing by default (`NA`, `NaN`, `null`, `#N/A`, and so on), matching the reference implementation's reader.

### What is logged instead of guessed

The importer never invents a value. Each of the following is logged once per message with the number of rows it affected and the first of them:

- Columns SURF does not define; they are dropped.
- Ligand and additive columns, which become `REAGENT`.
- A row with no `rxn_id`.
- A component with values but no SMILES, InChI, CAS number, or name; it is dropped.
- A CAS number whose check digit is wrong, such as a date a spreadsheet wrote over it, is kept as a `NAME` identifier. A check digit padded to two places, such as `91247-08-04`, is recorded as `91247-08-4`.
- Equivalents without `scale_mol`, or a solvent fraction without `scale_mol` and `concentration_mol_l`, become an `unmeasured` amount whose details hold the cell. A component with no amount at all is `unmeasured` with details `amount not reported in SURF`, as `convert_udm_to_ord` does for UDM.
- Solvent fractions that do not sum to 1 within 0.001. Each volume is still its fraction of the reaction volume as written.
- Several solvents with no fractions; their amounts are unmeasured.
- `scale_mol` or `concentration_mol_l` that no amount used.
- A temperature or time that is not a value, such as `overnight`; it is kept in `conditions.details`.
- A yield that is not a number; it is kept in the measurement's details.
- A `yieldtype` naming conversion. ORD records conversion per reaction rather than per product, so it stays a `YIELD`.
- A `provenance` cell with no email address. Without one, the name cannot be told from the organization, so the cell goes to `record_created.details`.

### Yields as percentages or fractions

The paper specifies yields in percent, but the reference implementation's own example data writes fractions of 1, and its reader decides by whether any `product_1_yield` exceeds 3. The converter does not guess. It reads percentages unless you pass `--yields-as-fractions`, and it warns when the values look like the other kind: no yield above 3 when reading percentages, or one above 3 when reading fractions.

---

## ORD → SURF

```bash
uv run python -m ord_schema.convert.scripts.convert_ord_to_surf \
    --input dataset.pb.gz \
    --output dataset.tsv
```

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | ORD Dataset: `.pb`, `.pb.gz`, `.pbtxt`, `.json`, or `.parquet` |
| `--output FILE` | `<input stem>.tsv` | Output path for the SURF file |

Export reverses the mapping above, with these choices:

- `rxn_id` is the submitted reaction ID when there is one, else `reaction_id`. A reaction with neither is written with an empty `rxn_id`, which SURF readers skip, and a warning.
- A component or product with no SMILES, InChI, CAS number, or name that SURF can hold is skipped, since import drops it, and all its fields are reported.
- `scale_mol` is the moles of the one input component marked `is_limiting`, or else of the smallest reactant. Each component's equivalents are its moles divided by that scale.
- `concentration_mol_l` is `scale_mol` over the total solvent volume, and each solvent's fraction is its share of that total. Both are written only when every solvent has a volume. Without a `scale_mol`, the fractions are still written, but the volumes they came from are reported as dropped.
- Only the first outcome is written, and only each product's first yield, NMR, and MS.
- A yield's analysis is written as its details when they read back as the same analysis type, as `isolated` for a weight of isolated species, and otherwise as the type's name, such as `LC`. Details that would read back as another type are reported as dropped, and so is an analysis that no text reads back as, such as `CUSTOM` without details.
- An NMR or MS cell holds the analysis details. An analysis type the text does not read back as, such as `MSMS`, is reported as dropped.
- A structure held only as a MolBlock or CXSMILES is written as the SMILES it reads as. The identifier itself is reported, since the cell reads back as a SMILES.
- A CAS number with a wrong check digit is not written, since import reads it as a name. An IUPAC name is written in the name column, and its type is reported, since it reads back as a `NAME`.
- The provenance cell is `name email ORCID organization` for a record creator with an email address. A username is reported, since import has no place for one. A creator without an email address is still written, but import reads that cell as `record_created.details`, so the creator's fields are reported.
- Text that import reads as empty, such as `NA`, `null`, or `None`, is not written, and its field is reported. Surrounding whitespace is not kept.
- Atmospheres and stirring methods are written as their enum names, such as `ARGON`. `UNSPECIFIED` is written as an empty cell. `CUSTOM` details are written only when import would read them back as `CUSTOM`, so details such as `argon` are reported instead.
- Numbers are written to six significant digits, since ORD stores single-precision floats.
- Columns appear in SURF order. The constant columns of SURF's template are always written, even when empty.

Every field the SURF file would not give back on import is reported after the export, with the number of reactions that held it. That covers fields SURF has no column for, and fields whose cell reads back as something else or not at all:

```text
The SURF file does not read back as these fields, which were dropped:
  setup.vessel.type: 12 of 12 reaction(s)
  workups.type: 12 of 12 reaction(s)
  ...
```

`dataset_to_surf` returns the same counts as `SurfTable.dropped`. Repeated fields and map entries are named without an index or key. A value that is written keeps its `precision` in the report, since SURF has no column for precision.

The dataset's own fields, such as its name and description, have no place in SURF either. A separate warning names the ones that were set; import takes `--name` and `--description` to give them back.

### Round trips

A SURF file read and written again comes back as written, except where import normalizes a cell:

- Atmospheres and stirring methods come back as enum names (`ar` → `ARGON`), and `UNSPECIFIED` / `UNKNOWN` cells come back empty.
- Ligands and additives come back as reagents.
- CAS numbers that were recorded as names come back in the `_name` column, and padded check digits come back unpadded.
- Solvent fractions that did not sum to 1 come back as shares of their sum, with `concentration_mol_l` adjusted to the same total volume.
- Yields read with `--yields-as-fractions` come back as percentages.

`ord_schema/convert/scripts/convert_ord_to_surf_test.py` checks this on the example data in `testdata/surf/`.

---

## Comparison with the UDM route

`testdata/surf/` holds rows of SURF's published `borylation_lit` and `minisci_lit` examples, together with the matching reactions from SURF's own UDM exports of them. `convert_surf_to_ord_test.py` reads both and checks that they agree. Both routes give the same compounds, roles, and amounts in mmol and mL, and the same yields, temperatures, times, procedures, and DOIs. They differ where the UDM file lacks something SURF has:

| | Direct SURF import | `convert_udm_to_ord` on the UDM export |
| --- | --- | --- |
| Compound identifiers | SMILES as written, plus InChI, CAS number, and name | MolBlock only |
| `rxn_id` | kept as the submitted reaction ID | not exported by `surf2udm.py` |
| Product role | `PRODUCT` | unset |
| Amounts and yields | as computed | rounded by `surf2udm.py`: amounts to four decimal places, temperature to two, time and yield to one |
| Atmosphere | from the `atmosphere` column | absent from some of SURF's published UDM exports, such as `minisci_lit.xml` |
| `source_type`, `rxn_type`, `rxn_name`, `rxn_tech`, stirring, yield type, NMR, MS | mapped as above | not in the UDM export |
| Record creator | the `provenance` cell, else the depositor flags | the depositor flags |
| Rows whose SMILES RDKit cannot parse | imported with the SMILES as written | dropped by `surf2udm.py` |

Use the UDM route when the UDM file is the only one you have.

---

## Using the library

```python
from ord_schema.convert import surf

dataset = surf.read_surf("reactions.tsv", name="Minisci", yields_as_fractions=True)
table = surf.dataset_to_surf(dataset)
print(table.columns[:5], len(table.rows), table.dropped.most_common(3))
surf.write_surf(dataset, "round_trip.tsv")
```

`surf_to_dataset` takes an iterable of lines instead of a path. Every reader raises `ValueError` when the header repeats a column.

# UDM → ORD Converter: User Guide

`convert_udm_to_ord.py` converts a UDM (Unified Data Model) v6.0.0 XML file exported from an ELN into an ORD `Dataset` protobuf file (`.pbtxt` or `.pb`).

Each UDM `<VARIATION>` element becomes one ORD `Reaction`.

To write an ORD `Dataset` back out as UDM, see [`convert_ord_to_udm_guide.md`](convert_ord_to_udm_guide.md).

---

## Requirements

```bash
uv sync
```

---

## Basic usage

```bash
uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
    --input my_reactions.xml \
    --output my_dataset.pbtxt
```

If `--output` is omitted, the output filename is derived from the `<TITLE>` in the UDM file (unsafe characters are replaced with `_`). Falls back to `ord_dataset.pbtxt` when no title is present.

---

## Options

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | Path to the UDM v6.0.0 XML file |
| `--output FILE` | `<title>.pbtxt` | Output path; suffix determines format (`.pbtxt` = text proto, `.pb` = binary) |
| `--name TEXT` | UDM `LEGAL/TITLE` | **Override** dataset name (`Dataset.name`) |
| `--description TEXT` | DOI-derived text | **Override** dataset description (`Dataset.description`) |
| `--username TEXT` | *(none)* | Depositor username on `record_created.person`, only when UDM has no `SCIENTIST` |
| `--person-name TEXT` | *(none)* | Depositor display name on `record_created.person`, only when UDM has no `SCIENTIST`. Distinct from `--name` |
| `--orcid TEXT` | *(none)* | Depositor ORCID on `record_created.person`, only when UDM has no `SCIENTIST` |
| `--email ADDRESS` | UDM `SCIENTIST/EMAIL` | **Fill gap** for `record_created.person.email` only. Not copied onto `experimenter` |
| `--created-date TEXT` | UDM `CREATION_DATE` | **Fill gap** for `record_created.time`; ORD requires a time |
| `--include-udm-xml` | off | Embed each source `REACTION` and shared document context in `provenance.reaction_metadata`; enable only when source redistribution is allowed |
| `--no-validate` | off | Skip ORD schema validation; useful for large batch jobs or partially complete data |

### CLI precedence (asymmetric on purpose)

Dataset packaging flags and reaction-provenance flags behave differently when both UDM and CLI supply a value:

| Kind | Flags | Both present? | Why |
| --- | --- | --- | --- |
| Dataset packaging | `--name`, `--description` | **CLI wins** (overrides UDM `TITLE` / DOI-derived text) | Naming the ORD Dataset is a deposit/packaging choice; same idea as other ORD scripts |
| Provenance gap-fill | `--email`, `--created-date` | **UDM wins**; CLI used only when UDM omits the field | `--email` fills `record_created.person.email` only. It is not written onto `experimenter` |
| Depositor, no scientist | `--username`, `--person-name`, `--orcid`, `--email` | CLI is `record_created.person`; `experimenter` stays unset | These flags identify who created the ORD record, not who ran the reaction |

`--name` is **not** a person identity flag. ORD still needs at least one of `--person-name`, `--username`, or `--orcid` (or UDM `SCIENTIST/NAME`) on `record_created.person`. A UDM scientist and the CLI depositor are never combined into one `Person`.

---

## Examples

**Convert and validate:**

```bash
uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
    --input screen.xml \
    --output screen.pbtxt
```

**Fill depositor provenance when UDM has no SCIENTIST / CREATION_DATE (e.g. SURF exports):**

```bash
uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
    --input surf_export.xml \
    --output surf_export.pbtxt \
    --name "SURF export" \
    --description "Literature Minisci screen" \
    --username ada \
    --person-name "Ada Lovelace" \
    --orcid 0000-0002-1825-0097 \
    --email ada@example.com \
    --created-date 2024-01-15
```

SURF files often nest chemistry under `VARIATION/SECTION` and write amounts as `0.3000 mmol`; the converter handles both. Empty `<LEGAL />` still needs `--name` / `--description` for ORD dataset validation.

`ord_schema/convert/scripts/testdata/sample_udm.xml` is a small synthetic UDM file you can convert locally. `ord_schema/convert/scripts/testdata/surf/` holds rows of two published SURF files with their UDM exports. For full examples, use [alexarnimueller/surf](https://github.com/alexarnimueller/surf) or [PistoiaAlliance/UDM](https://github.com/PistoiaAlliance/UDM). A SURF file can also be read directly, without the UDM export; see the [SURF guide](convert_surf_guide.md). Cite SURF as Nippa, Mueller, Atz, Konrad, Grether, Martin & Schneider (2023), "Simple User-Friendly Reaction Format," ChemRxiv, <https://doi.org/10.26434/chemrxiv-2023-nfq7h>.

**Convert without validation (faster, for drafts):**

```bash
uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
    --input screen.xml \
    --output screen.pbtxt \
    --no-validate
```

**Override dataset name and write binary format:**

```bash
uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
    --input screen.xml \
    --output screen.pb \
    --name "Suzuki Screen 2024-Q1" \
    --description "DOI: 10.1234/xyz"
```

**Batch convert a directory of UDM files (bash):**

```bash
mkdir -p ord_out
for f in udm_exports/*.xml; do
    uv run python -m ord_schema.convert.scripts.convert_udm_to_ord \
        --input "$f" \
        --output "ord_out/$(basename "${f%.xml}").pbtxt" \
        --no-validate
done
```

---

## Output format

The converter writes a standard ORD `Dataset` protobuf. Each reaction inside it has:

- `reaction_id` and `dataset_id` left unset; ord-data submission assigns them
- Role compounds (reactant, reagent, catalyst, solvent) share one `combined` input; each keeps its own role and amount
- Bare `REACTANT_ID` references grouped under one `REACTANT_IDS` input, or added to `combined` when another role block opened it
- Conditions, outcomes, notes, and provenance populated where UDM data is present
- `experimenter` from UDM `SCIENTIST` only; with no scientist, CLI flags fill `record_created.person` and the experimenter stays unset

To inspect the output:

```bash
# Print the text proto
cat my_dataset.pbtxt

# Load in Python
from ord_schema import datasets
ds = datasets.load_dataset("my_dataset.pbtxt", as_dataset=True)
print(len(ds.reactions), "reactions")
```

---

## Validation

By default the converter runs `validations.validate_datasets` before writing. If the dataset fails validation, the output file is **not** written and the converter exits with code 1:

```text
ERROR - Validation failed (use --no-validate to write anyway):
  reaction[0]: ...
```

Common reasons for validation failure:

- `SCIENTIST/EMAIL` missing and `--email` not supplied (ORD requires an email on `record_created.person` and every `record_modified` person; `--email` is not copied onto `experimenter`)
- `CREATION_DATE` missing and `--created-date` not supplied (ORD requires `record_created.time`)
- No UDM `SCIENTIST` and none of `--person-name` / `--username` / `--orcid` supplied on `record_created.person`
- Reaction has no inputs or outcomes (for example, a `REACTION` with only an `RXNSTRUCTURE` that is not reaction SMILES)

On these provenance gaps the converter prints a short Hint naming the CLI flag to pass. Use `--no-validate` to write the file anyway and validate it separately later.

**Validate after the fact — CLI (single file):**

```bash
uv run python -m ord_schema.scripts.validate_dataset \
    --input_pattern "my_dataset.pbtxt"
```

**Validate multiple files at once:**

```bash
# All .pbtxt files in a directory
uv run python -m ord_schema.scripts.validate_dataset \
    --input_pattern "ord_out/*.pbtxt"

# With parallel workers for large batches
uv run python -m ord_schema.scripts.validate_dataset \
    --input_pattern "ord_out/*.pbtxt" \
    --n_jobs 4

# Also check that reaction_id / dataset_id are well-formed ord- hashes
uv run python -m ord_schema.scripts.validate_dataset \
    --input_pattern "ord_out/*.pbtxt" \
    --validate_ids
```

**Validate after the fact — Python:**

```python
from ord_schema import datasets, validations

ds = datasets.load_dataset("my_dataset.pbtxt", as_dataset=True)
validations.validate_datasets({"my_dataset": ds})  # raises ValidationError if invalid
```

---

## License notice

The ORD repository uses the **CC-BY-SA** license. Do not submit converted data to `ord-data` unless you hold the authority to relicense the source data under CC-BY-SA. This warning is logged at the start of every conversion run. It is separate from the project contributor agreement, which covers code you submit to this repository—not permission to redistribute third-party UDM XML under CC-BY-SA.

---

## Warnings and what they mean

Converter and RDKit may print warnings during conversion. Most do **not** stop the run; treat them as data-quality notes.

| Warning message | Source | Cause | Safe to ignore? |
| --- | --- | --- | --- |
| `could not find number of expected rings. Switching to an approximate ring finding algorithm.` | RDKit | Unusual / incomplete MolBlock ring perception | Usually yes, if the molecule still parses and ORD validation passes |
| `molecule is tagged as 2D, but at least one Z coordinate is not zero. Marking the mol as 3D.` | RDKit | MolBlock dimension flag disagrees with coordinates | Usually yes; RDKit retags and continues |
| `Element 'H+' not found` / `Post-condition Violation` … `Failed Expression: anum > -1` | RDKit | MolBlock uses a non-element symbol (often proton `H+`) RDKit cannot look up | Usually yes for conversion. Structure often fails parse; converter then falls back to `NAME` (see MOLSTRUCTURE row below). Common in SPRESI-style exports |
| `Cannot convert '…' to unsigned int on line 4` | RDKit | Malformed MolBlock counts line (bad atom/bond counts) | Same as above — often followed by NAME fallback |
| `Explicit valence for atom # … is greater than permitted` | RDKit | Drawn valence / charge inconsistent with RDKit rules | Usually yes if conversion finishes; structure may still parse or fall back to NAME |
| `atom … has specified valence (…) smaller than the drawn valence …` | RDKit | Valence annotation disagrees with bonds in the MolBlock | Usually yes; RDKit noise on legacy drawings |
| `Warning: ambiguous stereochemistry - overlapping neighbors … ignored` | RDKit | Stereo wedge/hash geometry is ambiguous | Usually yes; stereo may be dropped for that atom |
| `WARNING: not removing hydrogen atom without neighbors` (and similar H cleanup messages) | RDKit | Odd explicit hydrogens in the MolBlock | Usually yes |
| `AMOUNT element has attributes but no text content; skipping.` | Converter | `<AMOUNT units="g"/>` with no value | No — fix the source UDM |
| `Non-finite AMOUNT value ...; skipping.` | Converter | Amount is `inf`, `nan`, or overflowing float | No — check the source value |
| `Molecule ... not found in MOLECULES lookup; recording ... as NAME.` | Converter | `MOL_ID` has no matching `<MOLECULE>`; the block's `NAME` or the ID is kept | No — fix dangling references |
| `Molecule ... not found in MOLECULES lookup; skipping.` | Converter | A role block with no `MOL_ID` and no `NAME` | No — the compound is dropped |
| `MOLSTRUCTURE for ... is not a readable MolBlock; recording NAME instead.` | Converter | RDKit cannot read the structure (often after `H+` / valence / counts-line errors above) | Often yes for conversion; **structure is lost**, molecule `@ID` or name kept as `NAME`. Same mol ID may warn many times if reused across reactions |
| `MOLSTRUCTURE for ... has no molfile entry; recording NAME instead.` | Converter | `<MOLSTRUCTURE>` repeats, and none of its entries is in `molfile` (or `mol`) format | Review — **structure is lost**; a SMILES or InChI entry is not mapped |
| `Multiple SCIENTIST elements found under VARIATION; using the first.` | Converter | The variation lists several scientists; ORD has one experimenter | Usually yes; the other scientists are not recorded |
| `Unsupported TEMPERATURE unit ...; skipping setpoint.` | Converter | Unit spelling not resolved by `ord_schema.units` for a `Temperature` message | Review — value may remain in `conditions.details` |
| `Unsupported reaction TIME unit ...; skipping reaction time.` | Converter | Unit spelling not resolved by `ord_schema.units` for a `Time` message | Review — value may remain in `conditions.details` (same as unsupported temperature units) |

To capture warnings (and errors) in a file, redirect **stderr** as well as stdout, e.g. `&> convert.log` or `2>&1 | tee convert.log`.

---

## Troubleshooting

**`sys.exit(1)` / "Input file not found"**
Check that `--input` points to an existing file.

**"Input file is not UDM format"**
The XML root element must be `<UDM>`. Check that you have a UDM v6.0.0 export, not a CambridgeSoft or other format.

**"Validation failed" with many errors after conversion**
Pass `--no-validate` to write the file, then load it and inspect the reactions manually. Consider filing a bug with a sanitised sample UDM file.

**Output filename contains `_` where you expected `/`**
Path separators in the UDM `<TITLE>` are replaced with `_` to avoid filesystem errors. Use `--output` to specify an exact path.

---

## Field mapping reference

See [`udm_to_ord_mapping.md`](udm_to_ord_mapping.md) for the full UDM → ORD field-by-field mapping table.

---

## Converter policies for incomplete UDM (domain experts to review)

Literature / ELN exports (especially Reaxys) often omit fields ORD validation requires. The converter applies the policies below so datasets can validate **without** inventing chemically wrong values. Domain experts: please comment if a policy should change.

| Situation | Converter policy | Rationale |
| --- | --- | --- |
| DOI like `10.1016/S0022-328X(00)99569-X` (parentheses in suffix) | Keep the full DOI (`parse_doi` allows balanced `(…)`) | Trimmed forms are regex artifacts and often do not resolve; the published DOI is kept |
| DOI wrapped in junk, e.g. `(doi:10.1038/s41586-020-2649-2)` | Normalize via `parse_doi`; trim a trailing `)` with no matching `(` in the match only when `(` appears before the DOI in the source string | ORD requires the stored DOI to equal the parsed form; bare suffixes ending in `)` are kept |
| DOI prefixed with URL or path junk (`https://doi.org/…`, `org/10.1016/…`) | Normalize via `parse_doi` before writing `provenance.doi` | Same as above |
| `<RXNSTRUCTURE>` with no `format` attribute (XSD default `rxn`) | `ReactionIdentifier` `CUSTOM`, details `"rxn"`; RXN text preserved | SPRESI-style exports use unattributed `$RXN` blocks |
| `<SAMPLE_MASS>` or `<VOLUME>` with no unit | Apply XSD defaults `g` and `L` | Same rule as unitless `AMOUNT` → `mol` |
| `VARIATION` has reagents but no `<PRODUCT>`; `REACTION` has `<PRODUCT_ID>` | Resolve `PRODUCT_ID` → `MOLECULES` and create an outcome product | ORD requires ≥1 outcome; Reaxys stores products as IDs at reaction level |
| `VARIATION` has `<REACTANT>` / `<REAGENT>` / `<CATALYST>` / `<SOLVENT>` and no addition-order field | One `combined` input; each block is its own component with its own role and amount | UDM does not record separate additions, so separate `ReactionInput`s would invent them |
| `VARIATION` has no role compounds; `REACTION` has `<REACTANT_ID>` | Resolve every ID through `MOLECULES` as a component of one shared `REACTANT_IDS` input (unmeasured amount) | Bare IDs contain no evidence for separate addition events |
| `VARIATION` has a `REAGENT`, `CATALYST`, or `SOLVENT` block and reactants only as `REACTANT_ID` | Add those reactants to the same `combined` input | A non-reactant role block must not hide the starting compounds |
| `REACTION` has no `<VARIATION>` | Emit one ORD reaction from reaction-level identifiers and ID fallbacks | Legal UDM shape; recover data rather than skip it. Non-SMILES identifier-only records may need `--no-validate` |
| Free-text `<PREPARATION>` (not a known env keyword) | Write the text to `notes.procedure_details`. Leave `setup.environment` unset | The text is the procedure. `setup.environment` is set only for a keyword such as `fume hood` |
| Input compound has no `<AMOUNT>` | Set `amount.unmeasured` with `type=CUSTOM`, `details="amount not reported in UDM"` | ORD requires an amount on every input; unmeasured is honest vs inventing a number |
| `<PRESSURE>` with **no unit** | Do **not** set `pressure.setpoint`; keep the exact value or the range (midpoint ± half-width, or a lone bound) in `conditions.details` | The XSD default is torr. Reaxys unitless values are not one scale (≈760, and also ~2 and ~4.5e6), so that default is not applied |
| `<MOLECULE>` has empty `<NAME/>` and no usable `MOLSTRUCTURE` | Use the molecule `@ID` string as a `NAME` identifier | Empty identifier values fail validation; ID preserves a stable handle |
| Multiple `<CONDITION_GROUP>` siblings | Set `conditions_are_dynamic = true`; summarize every group as a labeled stage in `conditions.details`; leave static setpoints unset | UDM defines siblings as one dynamic multi-stage profile |

### Multiple CONDITION_GROUPs

UDM allows several `<CONDITION_GROUP>` children under one `<CONDITIONS>` to describe a dynamic multi-stage profile. ORD has one `ReactionConditions` message with fields intended for this case.

#### What the converter does

1. Sets `conditions_are_dynamic = true`.
2. Writes every group to `conditions.details` as `Stage 1: ...; Stage 2: ...`. The first environment keyword sets `setup.environment`, and other preparation text goes to `notes.procedure_details`; those strings are left out of the stages. A later environment keyword stays in that stage.
3. Leaves static temperature, pressure, stirring, pH, and reaction-time fields unset instead of selecting one stage or merging unrelated stages.

Single groups still map supported exact or min/max values structurally. Complete ranges use midpoint + precision; one-sided bounds and unsupported fields such as buffer concentration remain in `conditions.details`.

Related: [`udm_to_ord_mapping.md` — Multiple CONDITION_GROUPs](udm_to_ord_mapping.md#multiple-condition_groups) · [full policy table](udm_to_ord_mapping.md#converter-policies-for-incomplete-udm-domain-review).

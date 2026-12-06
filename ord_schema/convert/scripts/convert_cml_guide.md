# CML ↔ ORD Converter: User Guide

`convert_cml.py` converts between CMLReact, the reaction vocabulary of the Chemical Markup Language ([Holliday, Murray-Rust & Rzepa 2006](https://doi.org/10.1021/ci0502698); schema at <http://www.xml-cml.org/schema/>), and ORD `Dataset` files, in both directions.

- `import` turns every CML `reaction` element in a document into one ORD `Reaction`.
- `export` writes a `Dataset` as a CML `reactionList`.

Neither format holds everything the other does. Each direction logs one warning per reaction naming what it did not carry over.

---

## Requirements

```bash
uv sync
```

XML is parsed with the standard library; structures in `atomArray`/`bondArray` form are read and written with RDKit, which `ord-schema` already depends on.

---

## Basic usage

```bash
uv run python -m ord_schema.convert.scripts.convert_cml import \
    --input reactions.cml \
    --output reactions.pbtxt \
    --person-name "Ada Lovelace" \
    --email ada@example.com \
    --created-date 2024-01-15

uv run python -m ord_schema.convert.scripts.convert_cml export \
    --input dataset.pbtxt \
    --output dataset.cml
```

The `--output` suffix of `import` picks the Dataset format, as in the other ORD scripts: `.pbtxt`, `.pb`, `.pb.gz`, `.parquet`, and so on. `export` reads any of those.

---

## Options

### `import`

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | Path to the CML file |
| `--output FILE` | *(required)* | Output path for the Dataset; the suffix picks the format |
| `--name TEXT` | `reactionList/@title` | Dataset name (`Dataset.name`) |
| `--description TEXT` | `reactionList/description` | Dataset description (`Dataset.description`) |
| `--username TEXT` | *(none)* | Depositor username on `provenance.record_created.person` |
| `--person-name TEXT` | *(none)* | Depositor display name on `record_created.person`. Distinct from `--name` |
| `--orcid TEXT` | *(none)* | Depositor ORCID iD on `record_created.person` |
| `--email ADDRESS` | *(none)* | Depositor email on `record_created.person`; ORD requires one |
| `--created-date TEXT` | *(none)* | `record_created.time`; ORD requires one |
| `--no-validate` | off | Skip ORD validation, to write skeleton reactions that lack required detail |

CML has no record of who deposited a reaction or when, so `provenance` is set only from these flags. Without them the reactions do not validate, and `import` stops with `Validation failed` unless `--no-validate` is given.

### `export`

| Flag | Default | Description |
| --- | --- | --- |
| `--input FILE` | *(required)* | Path to the ORD Dataset |
| `--output FILE` | *(required)* | Output path for the CML file |

---

## Examples

**Import and validate a fully described file:**

```bash
uv run python -m ord_schema.convert.scripts.convert_cml import \
    --input screen.cml --output screen.pbtxt \
    --person-name "Ada Lovelace" --email ada@example.com --created-date 2024-01-15
```

**Import skeleton reactions to fill in later:**

```bash
uv run python -m ord_schema.convert.scripts.convert_cml import \
    --input patents.cml --output patents.pbtxt --no-validate
```

**Export a compressed binary dataset:**

```bash
uv run python -m ord_schema.convert.scripts.convert_cml export \
    --input dataset.pb.gz \
    --output dataset.cml
```

**From Python:**

```python
import pathlib

from ord_schema.convert.scripts import convert_cml

dataset = convert_cml.cml_to_dataset(pathlib.Path("reactions.cml"))
text = convert_cml.dataset_to_cml(dataset)
```

`cml_to_reactions(root)` converts an already-parsed `ElementTree` element, and `reactions_to_cml(reactions, title=..., description=...)` writes a list of reactions without a Dataset.

---

## Import mapping

| CML | ORD |
| --- | --- |
| `reaction` | one `Reaction`, in document order; reactions inside a `reactionScheme` or `reactionStepList` are read as separate reactions |
| `reaction/@id` of the form `ord-<32 hex digits>` | `reaction_id`; other ids are not kept |
| `reaction/identifier` | `ReactionIdentifier` by convention: `smiles` → `REACTION_SMILES`, `cxsmiles` → `REACTION_CXSMILES`, `rinchi` → `RINCHI`, `rdfile` → `RDFILE`, `ord:<type>` → that type, anything else → `CUSTOM` with the convention in `details` |
| `reaction/name` | `ReactionIdentifier` `REACTION_TYPE` |
| `reaction/description` | `notes.procedure_details` |
| `reaction/@yield` (a fraction) | `YIELD` percentage on the sole product, when there is exactly one and it has no yield of its own |
| `reactantList/reactant` | one `ReactionInput` per reactant, role `REACTANT` unless `@role` names another |
| `spectatorList/spectator` | one `ReactionInput` per spectator, role `REAGENT` unless `@role` names another |
| `substanceList/substance` | one `ReactionInput` per substance, role from `@role`, then the list's `@role`, then `REAGENT` |
| `substanceList` with `@type` `solution` or `mixture`, or with its own `amount`; any nested `substanceList` | one `ReactionInput` whose components are its substances, keyed by the list's `@title` or `@id` |
| `productList/product` | `ProductCompound` in `outcomes[0]`, role `PRODUCT` unless `@role` names `BYPRODUCT` or `SIDE_PRODUCT` |
| participant `@title` | the `ReactionInput` key; otherwise the compound's name, then its `@id` |
| participant `@state` | `texture`: `solid`, `liquid`, `gas` → that type; other stateType values → `CUSTOM` with the state in `details` |
| `amount` on an input | `Compound.amount` (mass, moles, or volume) |
| `amount` on a product | a mass, moles, or volume becomes an `AMOUNT` measurement; a percentage becomes a `YIELD` measurement |
| `molecule/name` | `NAME`; `convention="iupac:name"` → `IUPAC_NAME`; `convention="cas:regno"` → `CAS_NUMBER` |
| `molecule/identifier` | `CompoundIdentifier` by convention: every convention export writes, then by the part after the colon: `smiles`, `cxsmiles`, `inchi`, `inchikey`, `cas`/`regno`, `cid`, `ord:<type>`; a value starting `InChI=` with no convention is read as `INCHI`; anything else → `CUSTOM` with the convention in `details` |
| `molecule/atomArray` and `bondArray` | `SMILES`, only when the molecule has no SMILES, CXSMILES, InChI, or MolBlock identifier |
| `molecule/@ref` or participant `@ref` | the `molecule` with that `@id`, looked up in the reaction and then the whole document; a `title` beside the `ref` is kept as a `NAME` too |
| `conditionList/scalar`, `dictRef` (or `title`) `temperature`/`temp` | `conditions.temperature.setpoint`; `@errorValue` → `precision` |
| … `pressure`/`press` | `conditions.pressure.setpoint` |
| … `time`/`duration`/`reactionTime` | `outcomes[0].reaction_time` |
| … `pH` | `conditions.ph` |
| any other `scalar`, and `conditionList/description` or `name` | a line of `conditions.details` |
| `reactionList/@title`, `reactionList/description` | `Dataset.name`, `Dataset.description`, unless `--name` or `--description` is given |

Conventions are matched case-insensitively: first whole, against the ones export writes (so `chemspider:id` reads back as `CHEMSPIDER_ID`), then by the part after the last colon, so `cml:smiles` and `daylight:smiles` both read as SMILES. Elements outside the CML namespace are reported by the prefix the document gave them.

## Export mapping

Export writes the reverse of the table above. Where a choice is needed:

| ORD | CML |
| --- | --- |
| `Dataset.name`, `Dataset.description` | `reactionList/@title`, `reactionList/description` |
| `reaction_id` | `reaction/@id` |
| `REACTANT` components | `reactantList/reactant` |
| every other input component | `substanceList/substance` with `@role` |
| an input of several components, none a reactant | a nested `substanceList` titled with the input key, `@type` `solution` if a component is a solvent and `mixture` otherwise |
| an input of one component | the participant's `@title` is the input key |
| `NAME`, `IUPAC_NAME` | `molecule/name`, the second with `convention="iupac:name"` |
| `SMILES`, `CXSMILES`, `INCHI`, `INCHI_KEY`, `CAS_NUMBER`, `PUBCHEM_CID`, `CHEMSPIDER_ID` | `molecule/identifier` with conventions `daylight:smiles`, `chemaxon:cxsmiles`, `iupac:inchi`, `iupac:inchikey`, `cas:regno`, `pubchem:cid`, `chemspider:id` |
| other identifier types | `molecule/identifier convention="ord:<type>"`; a `CUSTOM` identifier's `details` becomes its convention; MolBlock and XYZ values go in the element text |
| a compound RDKit can read | `molecule/atomArray` and `bondArray` as well, written by RDKit (kekulized; stereocenters carry `atomParity`) |
| units | from the CML SI (`si:`) and non-SI (`nonSi:`) unit dictionaries where they have an entry; mmol, mL, µL, nL, °F, psi, kpsi, Torr, and mmHg are not in those dictionaries and use the `unit:` prefix of text-mined CML |
| `YIELD` measurement | `product/amount units="unit:percent"` |
| `AMOUNT` measurement | `product/amount` |
| temperature, pressure, pH, `outcomes[0].reaction_time` | `conditionList/scalar` with `dictRef` `cmlDict:temperature`, `cmlDict:pressure`, `cmlDict:ph`, `cmlDict:time`; `precision` → `@errorValue` |
| `conditions.details` | `conditionList/description` |
| `notes.procedure_details` | `reaction/description` |

Inputs are written in `addition_order`, ties broken by key.

---

## Converter policies

| Situation | Policy | Rationale |
| --- | --- | --- |
| A participant or list has no `@role` | Reactants are `REACTANT`; spectators and substances are `REAGENT`; products are `PRODUCT` | CMLReact roles are optional free text |
| `@role` names no ORD role, e.g. `subst:indicator` | Fall back to the list's default and log it | Matching drops any prefix, folds case, and treats spaces and hyphens as underscores, so `subst:catalyst` and `Internal-Standard` still map |
| Reactants, spectators, and substances | Each is its own `ReactionInput` | CMLReact does not say which were added together |
| A `substanceList` typed `solution` or `mixture`, holding its own `amount`, or nested in another list | One `ReactionInput` | The document grouped these compounds as one addition |
| An input compound with several amounts | Keep the first mass or volume (or the first moles if there is neither) and log the rest | ORD holds one amount per compound; `parse_uspto.py` also prefers a mass or volume to moles |
| An input compound with no amount | `amount.unmeasured` with `type=CUSTOM`, `details="amount not reported in CML"` | ORD requires an amount on every input; export skips this placeholder silently, so round trips are clean |
| A percentage on an input | Log it | ORD has no yield or purity on inputs |
| `@count` other than 1 | Log it | ORD has no stoichiometric coefficient |
| A molecule with only atom arrays | Read the structure with RDKit into a `SMILES` identifier; stereochemistry (`atomParity`, `bondStereo`) is logged, not read | An identifier is required; a wrong stereo assignment is worse than none |
| Atom arrays RDKit cannot read (unknown element, valence error) | Log it and keep the participant by its title or name | The rest of the reaction is still useful |
| A `@ref` that matches no `@id`, or several | Log it; name the compound by the referring molecule's `@title`, then the participant's, then the reference | No structure to read |
| A second temperature, pressure, pH, or time scalar; any other scalar | Keep the text in `conditions.details` and log it | ORD has one setpoint per field |
| An ORD input holding a reactant and other components | Write each component apart and log the grouping | CML readers look for reactants in the `reactantList` |
| ORD fields CML cannot hold (`setup`, `workups`, `provenance`, stirring, illumination, later outcomes, analyses, amount `precision`, other measurement types, …) | Log each field path once per reaction | Export never invents a CML extension |

---

## Validation

`import` validates the Dataset before writing it, as `convert_udm_to_ord.py` does. Imports are often skeletons: CML has no provenance, and many documents name compounds without amounts or structures. Pass `--no-validate` to write them anyway, then fill in what is missing.

To check a written file:

```bash
uv run python -m ord_schema.scripts.validate_dataset --input_pattern=reactions.pbtxt
```

---

## Warnings and what they mean

Each reaction logs at most one warning per direction, listing every item it could not carry over with a count:

```text
CML reaction 0 (id 'suzuki'): not mapped: conditionList/scalar 'cmlDict:volume: 6 mL' (kept in details); reactant/@count '1.5'; reaction/ext:note
ORD reaction 3 (ord-0123…): not exported: conditions.stirring; inputs['ethanol'] grouping (2 components written apart); workups (x2)
```

| Item | Meaning |
| --- | --- |
| `<element>/<child>` or `<element>/@<attribute>` | An element or attribute the converter does not read. Foreign elements carry their document prefix, e.g. `reaction/dl:reactionSmiles` |
| `… (kept in details)` | The condition is preserved as text in `conditions.details` |
| `… (one amount per compound)` | A second amount on an input compound was dropped |
| `… (unreadable value or units)`, `(not a number)`, `(not a mass, moles, or volume)` | The amount was not parsed |
| `… (recorded as REAGENT)` | The role named no ORD role |
| `… (no unique molecule with that id)` | A `@ref` did not resolve |
| `… (structure does not sanitize)`, `(unknown element …)`, `(stereochemistry not read)` | Atom arrays were not read, or read without stereo |
| `<field path>` (export) | An ORD field with no CML counterpart |

A document with a `reactionScheme` or `reactionStepList` logs one more warning, since the steps become independent reactions.

To keep the log, redirect stderr: `2> convert.log`.

---

## Troubleshooting

**"Input file not found" / "Failed to parse XML"**
`import` exits with status 1. Check the path and that the file is well-formed XML.

**"No CML reaction elements found"**
The document has no `reaction` element in the CML namespace (or in no namespace).

**"Validation failed"**
Usually missing provenance: pass `--person-name` (or `--username`/`--orcid`), `--email`, and `--created-date`. Other failures are compounds without identifiers or amounts; use `--no-validate` and fill them in.

**Patent CML from NextMove/Lowe (the `dl:` namespace)**
`import` reads the CMLReact core of these files: compounds, `cml:smiles` and InChI identifiers, and amounts written as text such as `2.42 mmol`. It logs the `dl:` extensions (`dl:reactionSmiles`, `dl:source`, `dl:reactionAction`, `dl:propertyType`, …). [`parse_uspto.py`](parse_uspto.py) reads those extensions for the USPTO and NRD sets.

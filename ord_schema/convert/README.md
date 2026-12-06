# `ord_schema.convert`

Converters between ORD datasets and other reaction data formats. Import turns a file
in another format into a `Dataset`; export writes a `Dataset` out in that format, keeping
what the format can hold. The UDM and SURF exporters list every field the file would not
give back on import. RXN, RDfile, and SMILES carry only structures and roles, so their
imports are skeleton reactions to fill in.

| format | direction | script | guide |
| --- | --- | --- | --- |
| [UDM](https://github.com/PistoiaAlliance/UDM) 6.0.0 XML | both | `convert_udm_to_ord`, `convert_ord_to_udm` | [import](scripts/convert_udm_to_ord_guide.md), [export](scripts/convert_ord_to_udm_guide.md), [field mapping](scripts/udm_to_ord_mapping.md) |
| CMLReact | both | `convert_cml` (`import` / `export`) | [guide](scripts/convert_cml_guide.md) |
| MDL RXN and RDfile | both | `convert_rxn` | [reaction formats](../../docs/guides/reaction_formats.rst) |
| reaction SMILES and CXSMILES | both | `convert_reaction_smiles` | [reaction formats](../../docs/guides/reaction_formats.rst) |
| SURF | both | `convert_surf_to_ord`, `convert_ord_to_surf` | [guide](scripts/convert_surf_guide.md) |
| RInChI and RInChIKeys | export | `convert_rinchi` | [reaction formats](../../docs/guides/reaction_formats.rst) |
| CML from the NRD (USPTO) | import | `parse_uspto` | none; a one-off for the USPTO datasets, not part of the normal path |

The scripts live in [`scripts/`](scripts/). SURF and RInChI also have library modules:

| module | what it is for |
| --- | --- |
| [`surf.py`](surf.py) | reads and writes SURF, a tab-separated table of reactions, as a `Dataset` |
| [`rinchi.py`](rinchi.py) | computes RInChI, the IUPAC Reaction InChI, and its keys from an RXN block or component InChIs |

## Command-line entry points

```bash
python -m ord_schema.convert.scripts.convert_udm_to_ord --input=export.xml
python -m ord_schema.convert.scripts.convert_ord_to_udm --input=dataset.pb.gz

python -m ord_schema.convert.scripts.convert_cml import --input=reactions.cml --output=dataset.pbtxt
python -m ord_schema.convert.scripts.convert_cml export --input=dataset.pbtxt --output=reactions.cml

python -m ord_schema.convert.scripts.convert_rxn --input=reactions.rdf --output=dataset.pbtxt

python -m ord_schema.convert.scripts.convert_reaction_smiles --input=dataset.pb.gz \
    --output=reactions.smi

python -m ord_schema.convert.scripts.convert_rinchi --input=dataset.pb.gz --output=rinchis.tsv

python -m ord_schema.convert.scripts.convert_surf_to_ord --input=reactions.tsv
python -m ord_schema.convert.scripts.convert_ord_to_surf --input=dataset.pb.gz
```

`convert_rxn` and `convert_reaction_smiles` choose a direction from `--input`: an ORD
dataset is exported, and anything else is imported. Every option shown is required.
Each script takes optional ones too, so ask it for `--help` rather than reading this as
the whole interface.

## Test data

[`scripts/testdata/`](scripts/testdata/) holds the fixtures the converter tests read.
`generate_reaction_format_fixtures.py` rebuilds the reaction SMILES, RXN, and RDfile
fixtures, and [`surf/`](scripts/testdata/surf/) holds SURF and UDM rows from the SURF
reference release, with their source and license.

# `ord_schema`

The reference implementation of the Open Reaction Database schema: the protocol buffer
definitions themselves, and everything that builds, validates, stores, and queries them.

The serialized protos in
[ord-data](https://github.com/open-reaction-database/ord-data) are the
[source of truth](https://en.wikipedia.org/wiki/Single_source_of_truth). Every other
representation here is derived from them and reproducible from them, which is what lets a
derived form be rebuilt rather than reconciled when it disagrees.

```mermaid
flowchart TB
    subgraph author["authoring"]
        M["message_helpers<br/>macros, units, templating"]
        V["validations<br/>updates, resolvers"]
    end
    P["proto/<br/>Reaction, Dataset"]
    subgraph store["serialization"]
        PQ["parquet<br/>datasets, huggingface"]
        C["convert/<br/>UDM, CML, RXN, SMILES, SURF"]
    end
    subgraph read["reading at scale"]
        A["artifacts/<br/>projection, structures, pivot"]
        S["search/<br/>a grammar, a compiler, an executor"]
        O["orm/<br/>PostgreSQL mappers"]
    end
    M --> P
    V --> P
    P --> PQ
    P <--> C
    PQ --> A
    A --> S
    PQ --> O
```

## Building and checking a message

| module | what it is for |
| --- | --- |
| [`proto/`](proto/) | generated `dataset_pb2` / `reaction_pb2` and their type stubs, rebuilt from [`proto/ord-schema/proto/`](../proto/ord-schema/proto/) |
| [`message_helpers.py`](message_helpers.py) | the general-purpose toolkit: building messages, single-message I/O, and the canonical SMILES a compound resolves to |
| [`macros/`](macros/) | shorthand for the shapes people write repeatedly — solutions, workup steps |
| [`units.py`](units.py) | parses `"1.25 mmol"` into the united message that means it |
| [`templating.py`](templating.py) | enumerates a Dataset from one template reaction and a spreadsheet, or repeated sub-messages (outcomes, observations, measurements) within one reaction |
| [`resolvers.py`](resolvers.py) | turns a name or an identifier string into a structured message; calls external services |
| [`validations.py`](validations.py) | what a message must satisfy to be publishable |
| [`updates.py`](updates.py) | automated edits applied to a `Reaction` before it is stored |

## Storing a dataset

| module | what it is for |
| --- | --- |
| [`datasets.py`](datasets.py) | the entry point for whole-dataset I/O, dispatching on filename suffix |
| [`parquet.py`](parquet.py) | the Parquet serialization of a `Dataset`, and `DatasetView`, which streams a file rather than materializing it |
| [`huggingface.py`](huggingface.py) | fetches published datasets from the ord-data mirror and derived artifacts from ord-artifacts; needs the `huggingface` extra |
| [`atomic_io.py`](atomic_io.py) | write-then-rename helpers, so a failure partway leaves the previous file intact |
| [`convert/`](convert/) | converters to and from other reaction formats: UDM, CMLReact, MDL RXN and RDfile, reaction SMILES, SURF, and RInChI export ([README](convert/README.md)) |

A Parquet dataset is one row per `Reaction` — `reaction_id` plus the wire-format
`reaction` bytes — with the `Dataset` scalar fields in the footer under `ord.*` keys.
Random access by row group and streaming iteration both fall out of that; **field-level
questions do not**, since the reaction is still opaque bytes. That is what the two
query paths below exist for.

## Querying at scale

Two independent paths, neither of which replaces the protos. **Derived Parquet**, read
by a query engine:

- [`artifacts/`](artifacts/) restates the same reactions in shapes that can be read
  cheaply — a **projection** carrying every field as nested columns, a **structures**
  artifact carrying fingerprints for chemical search, and **pivots** over the repeated
  levels. Footer stamps make staleness detectable without reading column data.
  ([README](artifacts/README.md))
- [`search/`](search/) is the query layer over them, for callers who should not be
  writing SQL. A model emits a validated `Query`, and the library compiles it to one
  DuckDB statement whose worst case is one pass and a sort. ([README](search/README.md))

Or a **relational database**, for field-level queries against a live server, deprecated
in favor of the derived Parquet above:

- [`orm/`](orm/) maps the protos into PostgreSQL through SQLAlchemy, one table per
  message type. ([README](orm/README.md))

## Reviewing a dataset

Two subpackages, in development under
[#1043](https://github.com/open-reaction-database/ord-schema/issues/1043), each behind
its own extra:

- [`analysis/`](analysis/) summarizes what a dataset holds: which fields its reactions
  populate, its compounds and their roles, the same reactions as a table. Useful beyond
  review. Needs the `analysis` extra.
- [`review/`](review/) builds peer review on those summaries: dataset-level checks, a
  completeness score, and the report a reviewer reads. Needs the `review` extra, which
  installs `analysis`.

`review` may import from `analysis`, never the reverse;
[`dependencies_test.py`](dependencies_test.py) holds both to that.

## Command-line entry points

```bash
python -m ord_schema.scripts.validate_dataset --input_pattern='data/*/*.parquet'

python -m ord_schema.scripts.build_dataset --input_pattern='reactions/*.pbtxt' \
    --name=... --description=... --output=dataset.pb.gz

python -m ord_schema.scripts.enumerate_dataset --template=... --spreadsheet=... \
    --name=... --description=... --output=dataset.pb.gz

python -m ord_schema.scripts.enumerate_submessages --reaction=... --field=outcomes \
    --template=... --spreadsheet=... --output=reaction.pbtxt

python -m ord_schema.scripts.pb_to_parquet_dataset data/*/*.pb.gz --output=dataset.parquet
```

Every option shown is required; each script takes optional ones too, so ask it for
`--help` rather than reading this as the whole interface.

The converters to and from other reaction formats have their own entry points under
`ord_schema.convert.scripts`; see [convert/README.md](convert/README.md).

Deriving the query artifacts is separate, and runs in dependency order — projection
first, then structures and pivots from it; see
[artifacts/README.md](artifacts/README.md).

Installing, running the tests, and rebuilding the proto wrappers are in the
[repository README](../README.md).

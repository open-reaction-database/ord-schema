# Data conventions

Guidance for depositors on how to record something the schema can hold in more than one
shape. A convention is not enforced by
[`ord_schema.validations`](ord_schema/validations.py) — the schema accepts any of the
shapes, and this is the one to prefer so that data from different depositors answers the
same query.

Each entry records when it was agreed and what it was agreed in, so a reader can tell a
settled convention from a stale one. Propose a new one, or a change to an existing one,
by opening an issue.

## Compound stoichiometry

*Created 2023-07-04. Last updated 2023-07-04.*

Record stoichiometry in the `features` map of `Compound` or `ProductCompound`:

- the key is `stoichiometric_coefficient` or `stoichiometric_ratio`;
- the value is a `Data` message whose `float_value` carries the coefficient or ratio.

Discussion:
[#683](https://github.com/open-reaction-database/ord-schema/issues/683),
[#684](https://github.com/open-reaction-database/ord-schema/pull/684).

## Catalysts and ligands

*Created 2026-12-04. Last updated 2026-12-04.*

Record the compounds that make up a metal catalyst as below. The
[catalysts guide](docs/guides/catalysts.rst) explains each rule and gives complete
examples.

- `Compound.reaction_role` is `CATALYST` for the metal source, each ligand, and a
  preformed complex.
- Each `ReactionInput` is one addition: a metal source and a ligand added separately are
  separate inputs with distinct `addition_order` values; added together, they are
  components of one input.
- A complex is one structure, with dative bonds from neutral donors to the metal;
  π-bound ligands are drawn as disconnected fragments. A commercial compound also
  carries its `NAME` and `CAS_NUMBER`.
- `Compound.amount` is the amount weighed or dispensed, in moles or mass; the loading
  follows from the `is_limiting` reactant.
- A premix or prestir is ordered among the other additions, and its time and temperature
  go in `notes.procedure_details`.

Discussion:
[#382](https://github.com/open-reaction-database/ord-schema/issues/382),
[#1245](https://github.com/open-reaction-database/ord-schema/pull/1245).

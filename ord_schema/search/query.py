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

"""A query a model can emit, and its compilation to DuckDB SQL.

A model emits one of these rather than SQL. The reason is not safety alone -- bound
parameters already gave that -- but **cost**. SQL's expensive programs cannot be
enumerated, so every guard on generated SQL is a blacklist someone has to keep adding
to. This grammar has one relation, no join, no recursion, and no set-returning
function, so the worst program expressible in it is one pass over the corpus and a
sort. Expensive queries are not discouraged here; they are unwritable.

It reaches every column the projection has, because a column is a *parameter* rather
than part of the grammar: adding a field upstream adds a queryable column and costs
nothing here.

Two things the compiler settles that SQL leaves to whoever writes it:

* **Quantifiers are stated, never assumed.** A path crossing a repeated level is
  refused in a predicate unless an ``exists`` or ``forall`` binds it. The same intent in
  SQL is spelled ``UNNEST``, which silently means "any" *and* multiplies the row count.
  A ``Reduction`` is the one reading that needs no quantifier, because it names what to
  do with the elements instead of asking which of them match.
* **Repeated levels compile to list lambdas**, never to ``UNNEST`` in a ``FROM`` clause
  -- far costlier for identical answers, and the idiom every SQL tutorial teaches. A
  compiler cannot reach for the wrong one.

Co-membership survives, which a reaction-keyed flat table cannot express:
``exists(components, A and B)`` is one component that is both, while
``exists(components, A) and exists(components, B)`` is a reaction containing each.
They are different nodes rather than a subtlety of join keys.

Compounds are named, never spelled, and compared by identity rather than by spelling. A
structure predicate takes ``"compound": "thf"`` in place of a SMILES, and the executor
resolves the name through :mod:`ord_schema.resolvers`, so the model never writes a
structure. A comparison takes literals only: a resolved SMILES equal to a stored one as
a string means one canonicalizer spelled the two alike, which misses the same compound
drawn as another tautomer or protonation state, and which another RDKit release need
not reproduce. ``same_compound`` compares registration hashes instead.

Structure predicates -- ``substructure``, ``similarity``, ``same_compound``, and
``same_parent`` -- compile to a bitmap test rather than to chemistry. The chemistry runs
*outside* the query, against the :mod:`ord_schema.artifacts.structures` artifact
(:mod:`ord_schema.search.execute` is the driver), and the match set re-enters as a
bitmap parameter indexed by the corpus-wide ID -- the projection's ``structure_id`` plus
its file's offset: DuckDB permits no subquery inside a lambda expression, so the element
a quantifier binds cannot semi-join a match table, but it can test one integer against
a bitmap. The compiled SQL therefore references ``structure_offset``, a column only the
executor's relations carry -- the reactions and each pivot view it publishes, whose
rows come from every dataset and so each carry their own. A raw projection cannot answer
a structure query, which is the point: the IDs are dataset-local and only the executor
knows the offsets that make them one corpus-wide space.
"""

import dataclasses
import datetime
import difflib
import itertools
import json
import math
import re
import warnings
from collections.abc import Callable
from typing import Annotated, Any, Literal

import pyarrow as pa
from pydantic import AfterValidator, BaseModel, ConfigDict, Field, model_validator
from rdkit import Chem
from rdkit.Chem import rdChemReactions

# Aliased because ``pivot`` is the parameter name a caller passes an index under, and a
# module shadowed inside the function that needs it is a bug waiting for an edit.
from ord_schema.artifacts import arrivals, history, projection
from ord_schema.artifacts import pivot as pivot_levels

# The relation a compiled query reads: one row per reaction.
TABLE = "reactions"

# The relation over the arrivals artifacts, which a query reads only where it names
# ``first_commit``: alone where the query reads nothing besides ``reaction_id``;
# otherwise a filter on it is a semi-join, and grouping, measuring, or ordering by it
# joins it to TABLE. Kept out of TABLE because a join there runs for every query,
# reading it or not.
HISTORY_TABLE = "arrivals"

# How a compiled query reads HISTORY_TABLE: in place of TABLE, joined to it, or through
# a semi-join on reaction_id from a filter.
HistoryRoute = Literal["alone", "joined", "semi-joined"]

# The per-row column mapping a dataset-local structure_id into the corpus-wide ID
# space a bitmap parameter is indexed by. Supplied by the executor's relation and
# absent from the SCHEMA resolve() defaults to, so a model-supplied path does not reach
# it.
STRUCTURE_OFFSET = "structure_offset"

# The dataset each reaction came from. A projection is one file per dataset and names
# it only in its footer's ``ord.source_dataset_id`` stamp, so the executor supplies the
# column per file, as it supplies STRUCTURE_OFFSET; unlike that one, a query may read
# it. NULL for a projection whose source recorded no dataset ID.
DATASET_ID = "dataset_id"

# The columns TABLE holds: the projection's and DATASET_ID.
TABLE_SCHEMA = projection.SCHEMA.append(pa.field(DATASET_ID, pa.string()))

# What a query may name: TABLE's columns and each reaction's first commit, which
# HISTORY_TABLE holds. What resolve() and compile_query() resolve paths against, and
# what schema.describe() tells a model.
SCHEMA = TABLE_SCHEMA.append(pa.field(arrivals.COLUMN, history.TYPE))

# A literal as the caller binds it: one of the grammar's scalars, or the day a string
# names where it is compared against a date or timestamp column.
BoundValue = bool | int | float | str | datetime.date


# Consulted for an ``exists`` at the row whose body is one structure predicate on the
# element's own ``smiles`` and nothing else, given the path it quantifies over and a
# thunk naming the structure parameter the match set will bind under. Returns a row
# condition standing for the whole quantifier, or None to leave it compiled as a filter
# over the elements. The thunk is called only by an index that takes the clause, because
# a parameter named and left unbound is an error rather than a wasted name.
ElementIndex = Callable[[str, Callable[[], str]], str | None]


# Consulted for a quantifier at the row, given the path it ranges over. Returns the
# relation holding one row per element of that level, or None to leave the quantifier
# compiled as a filter over the elements. What the rows carry is ``pivot.LEVELS``, which
# this module reads from the schema rather than from the caller; the caller decides only
# whether the relation exists.
PivotIndex = Callable[[str], str | None]


@dataclasses.dataclass(frozen=True)
class _Routing:
    """Where a quantifier may be answered, besides by filtering the elements.

    Attributes:
        table: The relation the query reads. Carried because a semi-join has to
            qualify its correlation with it: the pivot holds a ``reaction_id`` of its
            own, so an unqualified outer reference binds to the *inner* one and the
            correlation compares a column to itself, which is true of every row.
        index: An occurrence index, consulted for an ``exists`` at the row.
        pivot: Pivoted levels, consulted after ``index`` and for ``forall`` too.
        enclosing: The alias and level of the pivot this clause is compiling inside,
            if it is inside one. A nested quantifier correlates to *that* rather than
            to the row: its level's ordinals extend the enclosing level's, and joining
            on the whole prefix is what keeps a measurement bound to the product it
            was reached through.
        history: The relation holding each reaction's first commit, or None where the
            corpus holds none and a clause naming one is refused.
        history_on_row: Whether the row the query reads carries ``first_commit`` --
            ``history`` joined to ``table``, or ``history`` alone -- so a clause reads
            it in place rather than through a semi-join.
        offset: What a structure ID read here adds to reach a corpus-wide one: the
            row's ``STRUCTURE_OFFSET`` at the reaction, and the pivot row's own where
            the clause reads one. A pivot holds every dataset's rows, so an offset left
            to bind outward takes an enclosing reaction's, which is another dataset's
            for every row but its own.
    """

    table: str
    index: ElementIndex | None = None
    pivot: PivotIndex | None = None
    enclosing: "tuple[str, pivot_levels.RepeatedLevel] | None" = None
    history: str | None = None
    history_on_row: bool = False
    offset: str = STRUCTURE_OFFSET


def executable_schema(schema: pa.Schema | None = None) -> pa.Schema:
    """Returns the schema of the relation a compiled query runs against.

    The executor's relation is ``TABLE_SCHEMA`` plus ``STRUCTURE_OFFSET``, so validating
    compiled SQL (:func:`ord_schema.search.sql.validate`) needs this schema whenever the
    query carries a structure predicate; ``TABLE_SCHEMA`` alone cannot bind it.

    Args:
        schema: Base schema; ``TABLE_SCHEMA`` by default.

    Returns:
        The base schema with the offset column appended.
    """
    base = schema if schema is not None else TABLE_SCHEMA
    return base.append(pa.field(STRUCTURE_OFFSET, pa.int64()))


_COMPARISONS = {"eq": "=", "ne": "<>", "lt": "<", "le": "<=", "gt": ">", "ge": ">="}
_ORDERED = frozenset({"lt", "le", "gt", "ge"})


def _is_numeric(leaf: pa.DataType) -> bool:
    """Returns whether ``leaf`` holds integers or floating-point numbers."""
    return pa.types.is_integer(leaf) or pa.types.is_floating(leaf)


def queried_type(leaf: pa.DataType) -> pa.DataType:
    """Returns the type a query reads a leaf as: its day for a timestamp, else itself.

    Each timestamp is the wall clock its source wrote, in whatever zone it wrote it:
    ``utc_offset_minutes`` beside it names that zone only where the record did, and
    sources write in many zones, so comparing them finer than a day would order times
    that were never on one clock. ``resolve`` casts to this type, and
    :func:`ord_schema.search.schema.describe` names it, so a model is told the type its
    query compares.

    Args:
        leaf: The type a path reaches in the schema.

    Returns:
        ``date32`` for a timestamp; ``leaf`` unchanged for anything else.
    """
    return pa.date32() if pa.types.is_timestamp(leaf) else leaf


def _is_temporal(leaf: pa.DataType) -> bool:
    """Returns whether ``leaf`` holds a day rather than a number.

    A timestamp does not count: ``resolve`` reads each one as its day, so one reaching
    a check here skipped that cast, and is refused rather than compared finer than a
    day.
    """
    return pa.types.is_date(leaf)


def _parsed_day(literal: str) -> datetime.date | None:
    """Returns the day a ``YYYY-MM-DD`` literal names, or None where it names none.

    Args:
        literal: The string the query compares a temporal column against.

    Returns:
        The day. None for any other spelling, a time of day or an offset after the
        date included, since a temporal column compares by day.
    """
    if not re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", literal):
        return None
    try:
        return datetime.date.fromisoformat(literal)
    except ValueError:
        return None


# A number as JSON spells one: what a model writes when it quotes a number it means.
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?")

# A boolean as JSON spells one.
_BOOLEANS = {"true": True, "false": False}


def _parsed_number(literal: str) -> int | float | None:
    """Returns the number a literal spells as JSON would, or None where it spells none.

    Args:
        literal: The string the query compares a numeric column against.

    Returns:
        An int for an integer spelling and a float otherwise. None for any other
        spelling, surrounding whitespace, ``NaN``, and ``Infinity`` included, and for a
        value too large to represent.
    """
    match = _NUMBER.fullmatch(literal)
    if match is None:
        return None
    if match.group(1) is None and match.group(2) is None:
        try:
            return int(literal)
        except ValueError:
            # More digits than Python converts a string to an int from.
            return None
    number = float(literal)
    return number if math.isfinite(number) else None


_TEXT = {"contains": "contains", "starts_with": "starts_with", "ends_with": "ends_with"}
_AGGREGATES = {
    "count": "count",
    "count_distinct": "count",
    "sum": "sum",
    "avg": "avg",
    "min": "min",
    "max": "max",
}

# Measure names are the only model-supplied strings that reach the SQL as text, rather
# than as parameters, without first resolving against the schema, so they are held to an
# identifier shape a quoting mistake cannot escape. They are quoted all the same, so one
# DuckDB would read as a keyword, such as order or true, stays a name.
_NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")

# Room for any one compound's name in the corpus, with margin: nearly every name ORD
# records for its compounds fits well within it, and the one name longer than this is
# several run together.
_COMPOUND_NAME_LENGTH = 500


def _compound_name(name: str) -> str:
    """Returns a structure predicate's compound name, refusing one unfit for a resolver.

    The name never reaches the SQL -- the executor hands it to the resolver and keys the
    match set by the SMILES that comes back -- so it need not be an identifier:
    "2-pyridone" and "acetic acid" are names.

    Args:
        name: The name as the query wrote it.

    Returns:
        The name, unchanged.

    Raises:
        ValueError: If the name is blank, has whitespace around it, or holds a
            character that does not print: a control or format character, or any
            separator but the ASCII space. The resolver would send any of these as part
            of the name and write it into its log line.
    """
    stripped = name.strip()
    if not stripped:
        raise ValueError("compound name is blank")
    if stripped != name:
        raise ValueError(f"compound name has surrounding whitespace: {name!r}")
    if not name.isprintable():
        raise ValueError(
            f"compound name holds a character that does not print: {name!r}"
        )
    return name


_CompoundName = Annotated[
    str,
    Field(
        min_length=1,
        max_length=_COMPOUND_NAME_LENGTH,
        description=(
            "A compound's name, resolved to a structure when the query runs. Any "
            "printable text with no whitespace around it."
        ),
    ),
    AfterValidator(_compound_name),
]


def _quoted(identifier: str) -> str:
    """Returns ``identifier`` quoted for DuckDB, any double quote in it doubled."""
    return '"' + identifier.replace('"', '""') + '"'


class QueryError(ValueError):
    """A query that cannot be compiled against the projection schema."""


def _explicit_hydrogens(pattern: Chem.Mol) -> int:
    """Returns how many of a query's atoms are hydrogens in their own right."""
    return sum(1 for atom in pattern.GetAtoms() if atom.GetAtomicNum() == 1)


@dataclasses.dataclass(frozen=True)
class StructureParameter:
    """A structure predicate the executor evaluates and binds as a bitmap.

    Exactly one of ``pattern`` and ``compound`` is set. ``pattern`` is a SMARTS for a
    substructure predicate and a SMILES for a similarity one, already validated;
    ``compound`` is a name still to be resolved at execution. ``chirality`` is a
    substructure predicate's, and False for every other kind, which has no use for it.
    """

    name: str
    op: str
    pattern: str | None
    compound: str | None
    threshold: float | None
    chirality: bool = False


@dataclasses.dataclass(frozen=True)
class Compiled:
    """A compiled query, and the parameters its execution still needs.

    ``structures`` are predicates the caller evaluates against the structures
    artifact, each bound as a bitmap over corpus-wide structure IDs; a query carrying
    any also references the ``STRUCTURE_OFFSET`` column, so it runs only against the
    executor's relation.

    ``limit`` is the row bound the SQL carries, which is the query's own where it asked
    for one within ``max_rows`` and ``max_rows`` where it did not. A caller comparing it
    against ``Query.limit`` learns whether the answer was cut short.

    ``literals`` maps a parameter name to the value the caller binds under it, already
    typed: a day compared against a date or timestamp column is a ``date`` rather than
    its spelling, and a quoted number or boolean compared against a column holding one
    is that number or boolean. No literal reaches ``sql`` as text.

    ``history_route`` is how ``sql`` reads the arrivals, recorded where the compiler
    routes ``first_commit``, or None where it reads none. A caller asks it rather than
    searching ``sql``, where a measure aliased like the relation spells its name too.
    """

    sql: str
    structures: tuple[StructureParameter, ...] = ()
    limit: int | None = None
    literals: dict[str, BoundValue] = dataclasses.field(default_factory=dict)
    history_route: HistoryRoute | None = None


@dataclasses.dataclass
class _Parameters:
    """What a compilation collects as its clauses compile, beyond the SQL it spells.

    Attributes:
        structures: Structure predicates the caller evaluates and binds as bitmaps.
        literals: Literal values, by the parameter name each binds under.
        semi_joins_history: Whether a clause reads the arrivals through a semi-join,
            which only the clause compiling it knows.
    """

    structures: list[StructureParameter] = dataclasses.field(default_factory=list)
    literals: dict[str, BoundValue] = dataclasses.field(default_factory=dict)
    semi_joins_history: bool = False

    def bind(self, value: BoundValue) -> str:
        """Records a literal, and returns the parameter name it binds under."""
        name = f"literal_{len(self.literals)}"
        self.literals[name] = value
        return name

    def copy(self) -> "_Parameters":
        """Returns an independent copy, for a compilation that may be dropped."""
        return _Parameters(
            list(self.structures), dict(self.literals), self.semi_joins_history
        )

    def adopt(self, other: "_Parameters") -> None:
        """Takes on what ``other`` collected, in place of what this one held."""
        self.structures[:] = other.structures
        self.literals.clear()
        self.literals.update(other.literals)
        self.semi_joins_history = other.semi_joins_history


@dataclasses.dataclass(frozen=True)
class _Resolved:
    """Where a path landed: the expression, whether it is a list, and its type."""

    expression: str
    repeated: bool
    type: pa.DataType


def _members(current: pa.Schema | pa.DataType) -> list[str]:
    """Returns the field names available on a schema or struct type."""
    if isinstance(current, pa.Schema):
        return list(current.names)
    if pa.types.is_struct(current):
        return [field.name for field in current]
    return []


def _lookup(
    current: pa.Schema | pa.DataType, name: str, path: str, allow_internal: bool
) -> pa.Field:
    """Returns the field ``name`` within ``current``, or raises QueryError."""
    members = _members(current)
    if name not in members:
        if not members:
            raise QueryError(f"{path}: {name!r} has no fields to descend into")
        # Internal fields are excluded from the suggestions, not just refused: a
        # near-miss like 'structure' must not teach the model the one name the schema
        # description withholds.
        candidates = [
            member
            for member in members
            if not projection.is_internal(current.field(member))
        ]
        close = difflib.get_close_matches(name, candidates, n=3)
        suggestion = f"; did you mean {', '.join(map(repr, close))}?" if close else ""
        raise QueryError(f"{path}: no field named {name!r}{suggestion}")
    field = current.field(name)
    if projection.is_internal(field) and not allow_internal:
        # Artifact-internal machinery (structure_id): its values are not stable across
        # builds, so a comparison against one is a wrong answer waiting to move.
        raise QueryError(f"{path}: {name!r} is internal to the artifacts")
    return field


def resolve(
    path: str,
    *,
    schema: pa.Schema = SCHEMA,
    root: str | None = None,
    allow_internal: bool = False,
) -> _Resolved:
    """Resolves a dotted path against the relation a query reads.

    Descending through a repeated level turns the expression into a list of the
    elements beneath it, so the caller can tell a scalar it may compare from a level it
    must quantify over.

    A leaf resolves to its ``queried_type``, cast where that differs: a timestamp to its
    ``DATE``, so every clause reading one -- a comparison, a reduction, a measure, a
    group, an ordering -- works by day.

    Args:
        path: Dotted column path, e.g. ``conditions.temperature.setpoint_kelvin``.
        schema: Schema or struct type to resolve within.
        root: Bound variable the path is relative to, inside a quantifier.
        allow_internal: Permit internal columns. Library-internal: the compiler reaches
            ``structure_id`` this way; a model-supplied path never sets it.

    Returns:
        The DuckDB expression, whether it evaluates to a list, and the type it reaches
        as ``queried_type`` reads it.

    Raises:
        QueryError: If the path is empty or names a field the schema does not hold.
    """
    if not path:
        raise QueryError("empty path")
    expression: str | None = None
    repeated = False
    current: Any = schema
    for part in path.split("."):
        field = _lookup(current, part, path, allow_internal)
        if expression is None:
            expression = part if root is None else f"{root}.{part}"
        elif repeated:
            expression = f"list_transform({expression}, lambda x: x.{part})"
        else:
            expression = f"{expression}.{part}"
        inner = field.type
        if pa.types.is_map(inner):
            expression = (
                f"flatten({expression})" if repeated else f"map_values({expression})"
            )
            repeated, current = True, inner.item_type
        elif pa.types.is_list(inner):
            if repeated:
                expression = f"flatten({expression})"
            repeated, current = True, inner.value_type
        else:
            current = inner
    queried = queried_type(current)
    if queried != current:
        expression = f"CAST({expression} AS {'DATE[]' if repeated else 'DATE'})"
    return _Resolved(expression or "", repeated, queried)


class _Node(BaseModel):
    """Base of every model below, refusing keys the model does not declare.

    Dropping an unknown key is the wrong default here because these models are how a
    query arrives from outside -- a dict, a JSON body, a tool call. Every field that
    narrows a query is optional or lives under a discriminated union, so a misspelled
    key does not fail: it validates to a query missing the clause the caller wrote,
    which for a top-level ``where`` is every reaction in the corpus. The caller sees a
    plausible answer to a question they did not ask, with nothing logged.
    """

    model_config = ConfigDict(extra="forbid")


class Value(_Node):
    """A comparison operand: a literal, bound as a parameter of its own type."""

    literal: bool | int | float | str


class And(_Node):
    """Every clause holds."""

    op: Literal["and"]
    clauses: list["Predicate"] = Field(min_length=1)


class Or(_Node):
    """At least one clause holds."""

    op: Literal["or"]
    clauses: list["Predicate"] = Field(min_length=1)


class Not(_Node):
    """The clause does not hold."""

    op: Literal["not"]
    clause: "Predicate"


class Quantifier(_Node):
    """Some, or every, element at a repeated level satisfies ``where``.

    Paths inside ``where`` are relative to the element bound here, which is what lets a
    single component be required to satisfy several conditions at once.
    """

    op: Literal["exists", "forall"]
    path: str
    where: "Predicate"


class Comparison(_Node):
    """A leaf compared against a literal.

    A compound is never a comparison's value. What a resolved name could be compared
    against is a ``smiles``, and equal spellings are not what makes two compounds the
    same; ``same_compound`` is that question.
    """

    op: Literal[
        "eq", "ne", "lt", "le", "gt", "ge", "contains", "starts_with", "ends_with"
    ]
    path: str
    value: Value

    @model_validator(mode="before")
    @classmethod
    def _refuse_compound(cls, data: Any) -> Any:
        # Refused here by name rather than left to Value's extra="forbid", whose
        # generic error invites the wrong repair: the name rewritten as a literal,
        # which compares spellings and matches nothing.
        value = data.get("value") if isinstance(data, dict) else None
        if isinstance(value, dict) and "compound" in value:
            path = data.get("path")
            if not (isinstance(path, str) and path.split(".")[-1] == "smiles"):
                path = "smiles"
            example = json.dumps(
                {"op": "same_compound", "path": path, "compound": value["compound"]}
            )
            raise ValueError(
                "a comparison's value is a literal, never a compound; ask for a "
                f"compound with same_compound on a compound's smiles: {example}"
            )
        return data


class NullCheck(_Node):
    """Whether the source recorded the leaf at all."""

    op: Literal["is_null", "not_null"]
    path: str


class Substructure(_Node):
    """The element's structure contains the query as a subgraph.

    ``path`` names a compound's ``smiles``. The query is a SMARTS pattern, or a
    compound name resolved to a molecule at execution; exactly one is given.

    A stereocenter drawn in the query is respected, as RDKit respects it: a pattern
    drawn as one enantiomer matches that enantiomer, not its mirror image or the same
    molecule recorded without stereo. ``chirality`` false ignores stereocenters, for a
    question about the molecule whatever its configuration. A query with no
    stereocenters matches the same structures either way.

    CXSMILES stereo groups count too. A structure recorded as a racemate (``&``) or as
    an unknown single enantiomer (``o``) matches a pattern drawn as either enantiomer,
    and a pattern drawn as a racemate matches only racemates.
    """

    op: Literal["substructure"]
    path: str
    smarts: str | None = None
    compound: _CompoundName | None = None
    chirality: bool = True

    @model_validator(mode="after")
    def _check(self) -> "Substructure":
        if (self.smarts is None) == (self.compound is None):
            raise ValueError("a substructure query is a smarts or a compound, not both")
        if self.smarts is not None:
            pattern = Chem.MolFromSmarts(self.smarts)
            if pattern is None:
                raise ValueError(f"SMARTS does not parse: {self.smarts!r}")
            if not pattern.GetNumAtoms():
                # An empty SMARTS parses to a zero-atom query whose fingerprint has
                # no bits, so the screen admits every structure and verification then
                # rejects all of them: a guaranteed-empty answer at full corpus cost.
                raise ValueError(f"SMARTS has no atoms: {self.smarts!r}")
            merged = Chem.MergeQueryHs(pattern)
            if _explicit_hydrogens(merged) < _explicit_hydrogens(pattern):
                # A stored molecule is built from SMILES, so its hydrogens are
                # implicit wherever they can be, and a query naming one as its own
                # atom matches nothing -- [H]OC finds no methanol, and says nothing
                # about why. Folding them into heavy-atom H counts asks the question
                # the corpus can answer.
                rewritten = Chem.MolToCXSmarts(merged)
                warnings.warn(
                    f"SMARTS {self.smarts!r} names hydrogens that a stored molecule "
                    f"holds implicitly, and would match nothing; rewritten as "
                    f"{rewritten!r}, with those hydrogens folded into heavy-atom H "
                    "counts",
                    # No fixed stacklevel reaches the caller: pydantic-core invokes
                    # this validator, so anything but the default points into pydantic.
                    stacklevel=1,
                )
                self.smarts = rewritten
            # Hydrogens that do not fold -- isotopic ([2H]), or with no heavy atom to
            # fold into ([H][H]) -- are left exactly as written. They cannot be
            # implicit in a stored molecule either, so they are real graph atoms that
            # the query already matches and screens for; many ORD reactions have an
            # [H][H] component, and rewriting or refusing those would lose them.
        return self


class Similarity(_Node):
    """The element's structure is Tanimoto-similar to the query molecule.

    Similarity is defined on the Morgan fingerprints in the structures artifact, so
    the screen is the whole answer and no verification step exists. ``path`` names a
    compound's ``smiles``. The query is a SMILES, or a compound name resolved at
    execution; exactly one is given.
    """

    op: Literal["similarity"]
    path: str
    smiles: str | None = None
    compound: _CompoundName | None = None
    threshold: float = Field(gt=0, le=1)

    @model_validator(mode="after")
    def _check(self) -> "Similarity":
        if (self.smiles is None) == (self.compound is None):
            raise ValueError("a similarity query is a smiles or a compound, not both")
        if self.smiles is not None:
            molecule = Chem.MolFromSmiles(self.smiles)
            if molecule is None:
                raise ValueError(f"SMILES does not parse: {self.smiles!r}")
            if not molecule.GetNumAtoms():
                # Its fingerprint has no bits, so Tanimoto against it is 0 for every
                # structure: a guaranteed-empty answer that still scans the corpus.
                raise ValueError(f"SMILES has no atoms: {self.smiles!r}")
        return self


def _check_molecule_query(node: "SameCompound | SameParent") -> None:
    """Raises unless a node names exactly one query molecule RDKit can read.

    Args:
        node: The predicate to check.

    Raises:
        ValueError: If it names both a SMILES and a compound or neither, or if the
            SMILES does not parse or holds no atoms. An empty molecule hashes to
            something no real structure carries: a guaranteed-empty answer that still
            costs a pass over the corpus.
    """
    if (node.smiles is None) == (node.compound is None):
        raise ValueError("a compound query is a smiles or a compound, not both")
    if node.smiles is not None:
        molecule = Chem.MolFromSmiles(node.smiles)
        if molecule is None:
            raise ValueError(f"SMILES does not parse: {node.smiles!r}")
        if not molecule.GetNumAtoms():
            raise ValueError(f"SMILES has no atoms: {node.smiles!r}")


class SameCompound(_Node):
    """The element's structure is the same compound, however either was drawn.

    An ``eq`` on a ``smiles`` compares spellings, and two drawings of one reagent are
    unequal: acetic acid and acetate, an amine and its ammonium, a 2-pyridone and its
    2-hydroxypyridine tautomer. This compares the ``mol_hash`` the structures artifact
    derives, which ignores protonation state, tautomer, and atom-map labels, so those
    match. Fragments and stereochemistry are not ignored: sodium acetate stays distinct
    from acetic acid, and enantiomers from each other.

    ``path`` names a compound's ``smiles``. The query is a SMILES, or a compound name
    resolved at execution; exactly one is given.
    """

    op: Literal["same_compound"]
    path: str
    smiles: str | None = None
    compound: _CompoundName | None = None

    @model_validator(mode="after")
    def _check(self) -> "SameCompound":
        _check_molecule_query(self)
        return self


class SameParent(_Node):
    """The element's structure is the same compound once counterions are set aside.

    What ``same_compound`` ignores, this ignores too, and the salt a reagent was sold
    as besides: sodium acetate matches acetic acid, and triethylamine hydrochloride
    matches triethylamine. Reagents whose parents differ still differ, so sodium
    carbonate does not match sodium acetate; reagents that *are* the salt are left
    whole, so sodium hydride does not match hydrogen and palladium acetate does not
    match acetic acid.

    It is the looser question of the two, and the looseness is the point: sodium and
    potassium carbonate share a parent and match here, which is right for "which
    reactions used carbonate" and wrong for a question about the sodium. Ask
    ``same_compound`` for that one.

    Only the counterions RDKit recognizes are set aside -- the halides, lithium,
    sodium, potassium, calcium, magnesium, and the usual acid counterions. A salt of
    something else, cesium carbonate among them, is left whole and matches only itself.

    ``path`` names a compound's ``smiles``. The query is a SMILES, or a compound name
    resolved at execution; exactly one is given.
    """

    op: Literal["same_parent"]
    path: str
    smiles: str | None = None
    compound: _CompoundName | None = None

    @model_validator(mode="after")
    def _check(self) -> "SameParent":
        _check_molecule_query(self)
        return self


def _reaction_templates(smarts: str) -> tuple[list[str], list[str], list[str]]:
    """Returns a reaction SMARTS's reactant, agent, and product templates as CXSMARTS.

    Atom maps are cleared, so a mapped template and the same template unmapped are one
    pattern; a template grouped with parentheses, ``(A.B)``, stays one template, both
    pieces in one molecule. Stereo groups stay with the templates that contain
    their atoms.

    Args:
        smarts: The reaction SMARTS.

    Returns:
        The CXSMARTS of each reactant, agent, and product template, in order.

    Raises:
        ValueError: If the SMARTS does not parse.
    """
    try:
        reaction = rdChemReactions.ReactionFromSmarts(smarts)
    except (ValueError, RuntimeError) as error:
        raise ValueError(f"reaction SMARTS does not parse: {smarts!r}") from error
    if reaction is None:
        raise ValueError(f"reaction SMARTS does not parse: {smarts!r}")
    sides = []
    for templates in (
        reaction.GetReactants(),
        reaction.GetAgents(),
        reaction.GetProducts(),
    ):
        side = []
        for template in templates:
            unmapped = Chem.Mol(template)
            for atom in unmapped.GetAtoms():
                atom.SetAtomMapNum(0)
            side.append(Chem.MolToCXSmarts(unmapped))
        sides.append(side)
    return sides[0], sides[1], sides[2]


# Most templates one side of a reaction SMARTS may hold. Giving each its own component
# costs a count per subset of two or more templates, 2^n - n - 1 of them, so the bound
# is what keeps a long SMARTS from compiling to an unbounded number of scans. Five
# covers the four components of an Ugi reaction with one to spare.
_MOST_TEMPLATES_PER_SIDE = 5


class ReactionSmarts(_Node):
    """The reaction matches a reaction SMARTS, each template on a molecule of its own.

    Each reactant template has to match an input component whose role is ``REACTANT``,
    each product template a product, and each agent template an input component in any
    other role. Every template has to match, and two templates on one side have to
    match two different molecules: ``C(=O)O.N`` names an acid and an amine, and a
    Boc-protected amine holding both groups is not that, even recorded twice. Grouping
    with parentheses, ``(C(=O)O.N)``, makes one template of both pieces, matched within
    one molecule. The RDKit cartridge's ``@>`` accepts any one template per side, which
    for a two-template query returns several times the reactions the query describes.
    Atom maps are ignored, as ``@>`` ignores them, so this says which molecules took
    part and not which atoms changed. ``chirality`` applies to every template, as it
    does to a ``substructure``.
    """

    op: Literal["reaction_smarts"]
    smarts: str
    chirality: bool = True

    @model_validator(mode="after")
    def _check(self) -> "ReactionSmarts":
        reactants, agents, products = _reaction_templates(self.smarts)
        if not (reactants or agents or products):
            raise ValueError(f"reaction SMARTS has no templates: {self.smarts!r}")
        for side in (reactants, agents, products):
            if len(side) > _MOST_TEMPLATES_PER_SIDE:
                raise ValueError(
                    f"reaction SMARTS has {len(side)} templates on one side, and at "
                    f"most {_MOST_TEMPLATES_PER_SIDE} are supported: {self.smarts!r}"
                )
        for template in (*reactants, *agents, *products):
            # Held to what a substructure accepts, so a template that would match
            # nothing is refused here rather than returning an empty answer.
            Substructure.model_validate(
                {"op": "substructure", "path": "smiles", "smarts": template}
            )
        return self


# The predicates the executor answers by evaluating chemistry outside the query and
# binding the match set as a bitmap over structure IDs; see ``_structure``.
StructurePredicate = Substructure | Similarity | SameCompound | SameParent

Predicate = Annotated[
    And
    | Or
    | Not
    | Quantifier
    | Comparison
    | NullCheck
    | Substructure
    | Similarity
    | SameCompound
    | SameParent
    | ReactionSmarts,
    Field(discriminator="op"),
]

And.model_rebuild()
Or.model_rebuild()
Not.model_rebuild()
Quantifier.model_rebuild()


# DuckDB's list aggregates, which ignore the nulls a list may hold. `count` filters
# rather than taking len(), which would count them, and coalesces because the
# projection spells an absent repeated level NULL rather than empty -- many reactions
# record no workups this way -- and len(NULL) is NULL, which would answer
# "how many does this reaction have" with "unknown" where the answer is none.
_REDUCERS = {
    "min": "list_min({expression})",
    "max": "list_max({expression})",
    "avg": "list_avg({expression})",
    "sum": "list_sum({expression})",
    "count": (
        "coalesce(len(list_filter({expression}, lambda value: value IS NOT NULL)), 0)"
    ),
}

# `count` over each value once. list_distinct drops the nulls as well as the repeats.
_DISTINCT_COUNT = "coalesce(len(list_distinct({expression})), 0)"

# The relation a pivoted reduction reads its elements from. A reduction is only ever
# compiled where the rows are reactions, and each subquery scopes its own alias, so one
# name serves every reduction in a query without shadowing the reactions it correlates
# to.
_REDUCTION_ALIAS = "r0"

# Reducers and aggregates whose values must be numbers, or for ``_EXTREMA`` numbers or
# days; see ``_check_combinable``. A sum over text is a DuckDB error rather than an
# answer, so it is refused where the query is compiled rather than where it runs.
_ARITHMETIC = frozenset({"min", "max", "avg", "sum"})

# The ones among them that only compare their values, so a day serves as well as a
# number: when a dataset was first recorded is a ``min`` over its records.
_EXTREMA = frozenset({"min", "max"})


class Reduction(_Node):
    """One value per reaction, reduced from a path that crosses a repeated level.

    An ordering key and an aggregate's argument both have to be scalar, which leaves
    "the highest-yielding reactions" unwritable: a yield lives under outcomes, products,
    and measurements, so the path resolves to a list rather than a number. This reduces
    that list to the one value the reaction is judged by, leaving the aggregate to
    combine those across reactions.

    ``where`` selects which elements are reduced, and is what separates "the highest
    yield" from "the highest percentage anything was measured at": a percentage is
    recorded for selectivity and purity too, so a reduction over the bare path answers
    a broader question than the one asked. Its paths are relative to the element, as
    they are inside a quantifier, and the element is the deepest repeated level the
    path crosses -- for
    ``outcomes.products.measurements.percentage.value`` that is a measurement, so
    ``type`` there means the measurement's own.

    Attributes:
        reduce: How to reduce the list. ``count`` counts the values that are present.
        path: A dotted path crossing at least one repeated level.
        where: Selects the elements to reduce; all of them when absent.
    """

    reduce: Literal["min", "max", "avg", "sum", "count"]
    path: str
    where: "Predicate | None" = None


class Measure(_Node):
    """One aggregate over the matching rows."""

    fn: Literal["count", "count_distinct", "sum", "avg", "min", "max"]
    path: str | Reduction | None = None
    name: str

    @model_validator(mode="after")
    def _check(self) -> "Measure":
        if not _NAME.match(self.name):
            raise ValueError(f"measure name is not an identifier: {self.name!r}")
        if self.fn != "count" and self.path is None:
            raise ValueError(f"{self.fn} needs a path")
        return self


class Aggregate(_Node):
    """Group the matching rows and measure each group.

    ``group_by`` paths must be scalar, so the number of groups is bounded by the values
    a column holds rather than by an explosion over a repeated level.

    Each ``group_by`` path is one column of the result, named by the whole path as
    written, and each measure is one named by its ``name``. No two may share a name,
    whatever their case.

    ``over`` changes what a row is. Without it the rows are reactions, and "how many
    reactions are automated" is a count of them. With it the rows are the elements of
    one repeated level, which is what "the most common solvent" asks for: solvents are
    not a column of a reaction, and no grouping of reactions can name one. Paths inside
    are then relative to the element, as they are inside a quantifier.

    Two filters, because there are two things to filter. This ``where`` selects the
    elements grouped -- the components that are solvents. The *query's* ``where``
    selects reactions, and says which reactions' elements are counted at all. "The most
    common solvents in reactions run above 350 K" needs both, and neither can say what
    the other says.

    One level, never nested, so the rows are that level's own cardinality rather than a
    product: the query stays one pass and a sort, over the pivot instead of over the
    projection. ``reaction_id`` is reachable as a measure path and is how a question
    about reactions is answered from a relation of elements -- a reaction using THF
    twice is one reaction and two rows.
    """

    over: str | None = None
    where: "Predicate | None" = None
    group_by: list[str] = Field(default_factory=list)
    measures: list[Measure] = Field(min_length=1)

    @model_validator(mode="after")
    def _element_filter_needs_elements(self) -> "Aggregate":
        if self.where is not None and self.over is None:
            raise ValueError(
                "aggregate.where selects the elements being grouped, so it needs an "
                "over; a condition on reactions is the query's own where"
            )
        return self

    @model_validator(mode="after")
    def _output_names_are_distinct(self) -> "Aggregate":
        # A consumer reads the result by column name, and an ordering names a column
        # too. Compared without regard to case, as DuckDB compares identifiers: an ORDER
        # BY naming one of two columns that differ only in case can sort by the other.
        seen: dict[str, tuple[str, str]] = {}
        outputs = [("group_by path", path) for path in self.group_by]
        outputs += [("measure", measure.name) for measure in self.measures]
        for kind, name in outputs:
            key = name.casefold()
            if key in seen:
                earlier_kind, earlier = seen[key]
                case = (
                    "" if name == earlier else " (names compare without regard to case)"
                )
                fix = (
                    "list each group_by path once"
                    if kind == "group_by path"
                    else "give this measure another name"
                )
                raise ValueError(
                    f"{kind} {name!r} repeats the {earlier_kind} {earlier!r}{case}; "
                    f"each output column needs its own name, so {fix}"
                )
            seen[key] = (kind, name)
        return self


class Order(_Node):
    """How to sort the result."""

    key: str | Reduction
    descending: bool = False


class Query(_Node):
    """A whole query: which reactions, optionally grouped and measured."""

    where: Predicate | None = None
    aggregate: Aggregate | None = None
    order_by: list[Order] = Field(default_factory=list)
    limit: int | None = Field(default=None, gt=0)


def _literal(
    value: Value, parameters: _Parameters, leaf: pa.DataType | None = None
) -> str:
    """Returns the parameter a value binds under, recording what it binds.

    Args:
        value: The literal to compile.
        parameters: What the compilation binds so far, appended to with this value.
        leaf: The type it is compared against, which types a string literal: the day
            it names against a temporal column, the number or boolean it spells against
            a numeric or boolean one. Without it a string binds as text.

    Returns:
        The SQL operand: a ``$``-parameter, never the value itself.

    Raises:
        QueryError: If a string compared against a temporal, numeric, or boolean
            column spells no value of that type.
    """
    bound: BoundValue = value.literal
    if isinstance(bound, str) and leaf is not None:
        if _is_temporal(leaf):
            # Bound as a day rather than as its spelling: a string beside a DATE
            # compares as text in DuckDB and answers by spelling.
            day = _parsed_day(bound)
            if day is None:
                raise QueryError(f"{bound!r} is not an ISO 8601 date, YYYY-MM-DD")
            bound = day
        elif _is_numeric(leaf):
            number = _parsed_number(bound)
            if number is None:
                raise QueryError(f"{bound!r} is not a number")
            bound = number
        elif pa.types.is_boolean(leaf):
            if bound not in _BOOLEANS:
                raise QueryError(f"{bound!r} is neither true nor false")
            bound = _BOOLEANS[bound]
    return f"${parameters.bind(bound)}"


def _check_operand(node: Comparison, resolved: _Resolved) -> None:
    """Raises if the operator or the value does not suit the leaf's type.

    Args:
        node: The comparison being compiled.
        resolved: Where its path landed.

    Raises:
        QueryError: If the comparison cannot be meant.
    """
    leaf = resolved.type
    if node.op in _TEXT and not pa.types.is_string(leaf):
        raise QueryError(f"{node.path}: {node.op} needs a text column, not {leaf}")
    if node.op in _ORDERED and not (_is_numeric(leaf) or _is_temporal(leaf)):
        raise QueryError(
            f"{node.path}: {node.op} needs a numeric or temporal column, not {leaf}"
        )
    literal = node.value.literal
    if isinstance(literal, str) and _is_temporal(leaf):
        # Parsed here rather than left to _literal, so the path is in the message.
        if _parsed_day(literal) is None:
            if _parsed_day(literal[:10]) is not None and literal[10:11] in ("T", " "):
                # Refused rather than read as its day, which would answer a question
                # about a moment with every reaction that day.
                raise QueryError(
                    f"{node.path}: timestamps compare by day, and {literal!r} carries "
                    "a time; write the date alone, as YYYY-MM-DD"
                )
            raise QueryError(
                f"{node.path}: holds {leaf}, compared against {literal!r}, which is "
                "not an ISO 8601 date, YYYY-MM-DD"
            )
    elif isinstance(literal, str) and _is_numeric(leaf):
        # A quoted number reads as the number, as a date's spelling reads as its day:
        # the column's type says what the string can mean.
        if _parsed_number(literal) is None:
            raise QueryError(
                f"{node.path}: holds {leaf}, compared against {literal!r}, which is "
                "not a number"
            )
    elif isinstance(literal, str) and pa.types.is_boolean(leaf):
        if literal not in _BOOLEANS:
            raise QueryError(
                f"{node.path}: holds {leaf}, compared against {literal!r}, which is "
                "neither true nor false"
            )
    elif isinstance(literal, str) and not pa.types.is_string(leaf):
        raise QueryError(f"{node.path}: holds {leaf}, compared against a string")
    if isinstance(literal, bool) and not pa.types.is_boolean(leaf):
        raise QueryError(f"{node.path}: holds {leaf}, compared against a boolean")
    if (
        isinstance(literal, int | float)
        and not isinstance(literal, bool)
        and not _is_numeric(leaf)
    ):
        raise QueryError(f"{node.path}: holds {leaf}, compared against a number")


def _leaf(node: Any, resolved: _Resolved, parameters: _Parameters) -> str:
    """Compiles a comparison or null check against an already-resolved scalar."""
    if isinstance(node, NullCheck):
        keyword = "NULL" if node.op == "is_null" else "NOT NULL"
        return f"{resolved.expression} IS {keyword}"
    _check_operand(node, resolved)
    operand = _literal(node.value, parameters, resolved.type)
    if node.op in _TEXT:
        return f"{_TEXT[node.op]}({resolved.expression}, {operand})"
    return f"{resolved.expression} {_COMPARISONS[node.op]} {operand}"


def _structure_parameter(
    node: "StructurePredicate",
    structures: list[StructureParameter],
) -> str:
    """Returns the parameter name for a structure predicate, reusing an equal one.

    Deduplicated by content so the executor screens and verifies each distinct
    predicate once, however many times the query states it.

    Args:
        node: The structure predicate to name.
        structures: Parameters named so far, appended to when this one is new.

    Returns:
        The parameter name to bind the predicate's bitmap under.
    """
    pattern = node.smarts if isinstance(node, Substructure) else node.smiles
    threshold = node.threshold if isinstance(node, Similarity) else None
    chirality = isinstance(node, Substructure) and node.chirality
    for existing in structures:
        if (
            existing.op,
            existing.pattern,
            existing.compound,
            existing.threshold,
            existing.chirality,
        ) == (node.op, pattern, node.compound, threshold, chirality):
            return existing.name
    parameter = StructureParameter(
        name=f"structure_{len(structures)}",
        op=node.op,
        pattern=pattern,
        compound=node.compound,
        threshold=threshold,
        chirality=chirality,
    )
    structures.append(parameter)
    return parameter.name


def _structure(
    node: "StructurePredicate",
    scope: str | None,
    schema: Any,
    structures: list[StructureParameter],
    offset: str,
) -> str:
    """Compiles a structure predicate to a bitmap test on the element's structure ID.

    The chemistry happens in the executor; what compiles here is only the re-entry of
    its match set. The null guard keeps a compound with no recorded structure from
    reading as a match under negation-free semantics: no structure, no match.

    Args:
        node: The structure predicate to compile.
        scope: Bound variable the path is relative to, or None at the row.
        schema: Schema or struct type the path resolves within.
        structures: Parameters named so far, appended to when this one is new.
        offset: What the element's dataset-local ID adds to index the bitmap; see
            ``_Routing.offset``.

    Returns:
        The DuckDB expression testing the element's ID against the predicate's bitmap.

    Raises:
        QueryError: If the path does not name a compound's ``smiles``, or crosses a
            repeated level without a quantifier to say which element is meant.
    """
    parts = node.path.split(".")
    if parts[-1] != "smiles":
        raise QueryError(
            f"{node.path}: {node.op} applies to a compound ``smiles`` column"
        )
    resolved = resolve(node.path, schema=schema, root=scope)
    if resolved.repeated:
        raise QueryError(
            f"{node.path}: crosses a repeated level, so whether it means any or every "
            "element is unstated; wrap it in an exists or forall"
        )
    identifier_path = ".".join([*parts[:-1], "structure_id"])
    try:
        identifier = resolve(
            identifier_path, schema=schema, root=scope, allow_internal=True
        )
    except QueryError as error:
        raise QueryError(
            f"{node.path}: {node.op} needs a compound smiles, and this smiles has no "
            f"structure ID beside it ({error})"
        ) from error
    parameter = _structure_parameter(node, structures)
    return (
        f"({identifier.expression} IS NOT NULL AND get_bit(CAST(${parameter} AS "
        f"BITSTRING), ({identifier.expression} + {offset})::INTEGER) = 1)"
    )


def _element_structure(node: "Quantifier") -> "StructurePredicate | None":
    """Returns an ``exists`` body's lone structure predicate, or None if it asks more.

    The shape an element index can answer: one structure predicate on the element's own
    ``smiles`` and nothing else. A field of the element beside it -- the role, an
    amount -- is a condition no index row carries, so the elements answer it.

    Args:
        node: The quantifier to read.

    Returns:
        The structure predicate, or None if the body is anything else -- a ``forall``,
        a negation, a disjunction, a nested quantifier, any condition beside the
        structure, or a structure predicate on another path.
    """
    if node.op != "exists":
        return None
    clauses = node.where.clauses if isinstance(node.where, And) else [node.where]
    if len(clauses) != 1:
        return None
    (clause,) = clauses
    if not isinstance(clause, StructurePredicate) or clause.path != "smiles":
        return None
    return clause


def _pivot_target(
    path: str, routing: _Routing
) -> "tuple[pivot_levels.RepeatedLevel, tuple[str, ...], pa.DataType] | None":
    """Returns the pivot a quantifier over ``path`` would range within, or None.

    Args:
        path: The quantifier's path, relative to the enclosing element if there is one.
        routing: Where this quantifier may be answered; its ``enclosing`` says which
            element the path is relative to.

    Returns:
        The level, the remaining segments from its element down to the value, and the
        type they reach -- or None if no pivot covers the path, or the level found is
        not a descendant of the enclosing one, which leaves no ordinal prefix to say
        which outer element an inner one belongs to.
    """
    if routing.enclosing is None:
        return pivot_levels.reach(path)
    alias_level = routing.enclosing[1]
    # A nested quantifier's path is relative to the element it sits inside, so the
    # level it names is that element's level extended by it.
    reached = pivot_levels.reach(f"{alias_level.path}.{path}")
    if reached is None:
        return None
    outer = alias_level.ordinals
    return reached if reached[0].ordinals[: len(outer)] == outer else None


def _pivoted(
    node: "Quantifier",
    parameters: _Parameters,
    depth: int,
    routing: _Routing,
) -> str | None:
    """Returns a semi-join standing for a quantifier, or None to leave it to the level.

    A pivot holds one row per element, so ``exists`` is a semi-join and ``forall`` is
    the absence of a counterexample. An ``exists`` at the row is written as ``IN``,
    which DuckDB plans as a plain hash semi-join where it plans a correlated ``EXISTS``
    through a delimiter join; the subquery leaves out rows naming no reaction, so a
    ``NOT`` around the condition never meets the NULL that would make ``NOT IN`` answer
    NULL for every reaction and return nothing. A nested ``exists`` correlates on the
    enclosing element's ordinals as well, and a ``forall`` is the absence of a
    counterexample, so both are written as ``EXISTS``, which answers the same on a
    corpus holding a NULL ``reaction_id`` and on one that does not.

    The body compiles against the element's *pruned* type, so a path reaching a field
    the pivot dropped -- anything repeated -- raises and this declines, leaving the
    quantifier to the elements. That is what keeps the covered set honest without a
    second list of what a pivot can answer.

    A level the source never recorded has no rows here, which is what the nested form
    means by folding NULL to an empty level: no element satisfies an ``exists``, and a
    ``forall`` has no counterexample.

    Args:
        node: The quantifier to compile.
        parameters: What the compilation binds so far, appended to by the body.
        depth: How many quantifiers enclose this one, which names its variable.
        routing: Where this quantifier may be answered; its ``pivot`` names the
            relation, and its ``table`` qualifies the correlation.

    Returns:
        The condition, or None if no pivot holds the level or the body asks for
        something its rows do not carry.
    """
    if routing.pivot is None:
        return None
    reached = _pivot_target(node.path, routing)
    if reached is None:
        return None
    level, remainder, element_type = reached
    variable = f"x{depth}"
    # Compiled into a throwaway copy: a body that raises partway would otherwise leave
    # this quantifier's parameters behind for a compilation that no longer wants them.
    taken = parameters.copy()
    try:
        body = _predicate(
            node.where,
            ".".join([variable, pivot_levels.ELEMENT, *remainder]),
            element_type,
            taken,
            depth + 1,
            dataclasses.replace(
                routing,
                enclosing=(variable, level),
                offset=f"{variable}.{STRUCTURE_OFFSET}",
            ),
        )
    except QueryError:
        return None
    # Asked for only once the body is known to resolve, because supplying a pivot is
    # what builds it: a level unnested over ORD is a pass over every reaction, and a
    # body reaching a repeated field would otherwise pay it and then decline anyway.
    table = routing.pivot(level.path)
    if table is None:
        return None
    parameters.adopt(taken)
    # S608: the relation is named by this module's own walk of the schema, and every
    # fragment of the body is an expression resolved against that walk's element type.
    if routing.enclosing is None:
        if node.op == "exists":
            return (
                f"{routing.table}.{pivot_levels.REACTION_ID} IN ("  # noqa: S608
                f"SELECT {variable}.{pivot_levels.REACTION_ID} FROM {table} AS "
                f"{variable} WHERE {variable}.{pivot_levels.REACTION_ID} IS NOT NULL "
                f"AND {body})"
            )
        correlation = [
            f"{variable}.{pivot_levels.REACTION_ID} = "
            f"{routing.table}.{pivot_levels.REACTION_ID}"
        ]
    else:
        alias, outer_level = routing.enclosing
        # Joined on the whole ordinal prefix, not merely the reaction: a measurement
        # reached through a product belongs to *that* product, and correlating on
        # anything less returns reactions where the two clauses hold of different
        # elements.
        correlation = [
            f"{variable}.{pivot_levels.REACTION_ID} = "
            f"{alias}.{pivot_levels.REACTION_ID}",
            *(
                f"{variable}.{ordinal} = {alias}.{ordinal}"
                for ordinal in outer_level.ordinals
            ),
        ]
    inner = (
        f"SELECT 1 FROM {table} AS {variable} "  # noqa: S608
        f"WHERE {' AND '.join(correlation)} AND "
    )
    condition = f"{inner}{body}" if node.op == "exists" else f"{inner}NOT ({body})"
    return f"{'' if node.op == 'exists' else 'NOT '}EXISTS ({condition})"


def _quantifier(
    node: "Quantifier",
    scope: str | None,
    schema: Any,
    parameters: _Parameters,
    depth: int,
    routing: _Routing,
) -> str:
    """Compiles a quantifier to a filter over the elements at a repeated level.

    The element is bound to a fresh variable, and the body compiles against *it* rather
    than against the row, which is what lets one component be required to satisfy
    several conditions at once.

    An ``index`` that can answer the body replaces the filter with whatever condition
    it returns, which is how a caller holding a precomputed index over elements spends
    it without the rest of the query changing. Offered only at the row, since a
    condition on the row is not a condition on an enclosing element, and only for
    ``exists``: an index shows the elements that match, never that every element does.

    Args:
        node: The quantifier to compile.
        scope: Bound variable the path is relative to, or None at the row.
        schema: Schema or struct type the path resolves within.
        parameters: What the compilation binds so far, appended to by the body.
        depth: How many quantifiers enclose this one, which names its variable.
        routing: Where this quantifier may be answered besides the elements. Its
            ``index`` is consulted for an ``exists`` at the row; its ``pivot`` is
            consulted after that, and for ``forall`` too, because a pivot holds every
            element rather than only the ones carrying a structure.

    Returns:
        The DuckDB expression filtering the level, true when the quantifier holds. A
        level the source never recorded is a level with no elements: the projection
        writes NULL there rather than an empty list, and ``len`` of NULL is NULL, so
        both forms are folded to what an empty level means -- no element satisfies an
        ``exists``, and a ``forall`` has no counterexample. Left as NULL, a reaction
        without workups would answer neither yes nor no to a question about them, and
        so would vanish from ``NOT exists`` -- where an indexed quantifier, which knows
        only whether the index holds a matching occurrence, says true.

    Raises:
        QueryError: If the path does not reach a repeated level.
    """
    # Offered before the path is resolved, because inside a pivot it cannot be: the
    # enclosing element's type is pruned of exactly the repeated fields a nested
    # quantifier ranges over, so resolving first would raise and decline every one.
    if routing.pivot is not None and routing.enclosing is not None:
        condition = _pivoted(node, parameters, depth, routing)
        if condition is not None:
            return condition
    resolved = resolve(node.path, schema=schema, root=scope)
    if not resolved.repeated:
        raise QueryError(
            f"{node.path}: {node.op} needs a repeated level, and this path reaches "
            f"{resolved.type}; compare it directly instead"
        )
    # Offered at the row only. A nested quantifier's path is element-relative and would
    # not match an index's absolute paths anyway, so the scope check is defense in
    # depth rather than the working guard.
    if routing.index is not None and scope is None:
        structure = _element_structure(node)
        if structure is not None:
            # The thunk defers naming the structure parameter until the index accepts.
            # A declined clause allocates through its element compilation instead, and
            # _structure_parameter dedupes by content, so early or late it is one name.
            condition = routing.index(
                node.path,
                lambda: _structure_parameter(structure, parameters.structures),
            )
            if condition is not None:
                return condition
    # A nested quantifier was offered the pivot above, before its path was resolved.
    # Inside a list lambda there is nothing to correlate to, so the elements answer it.
    if routing.pivot is not None and scope is None:
        condition = _pivoted(node, parameters, depth, routing)
        if condition is not None:
            return condition
    variable = f"e{depth}"
    body = _predicate(
        node.where,
        variable,
        resolved.type,
        parameters,
        depth + 1,
        routing,
    )
    if node.op == "exists":
        return (
            f"coalesce(len(list_filter({resolved.expression}, "
            f"lambda {variable}: {body})) > 0, false)"
        )
    # No counterexample, which is vacuously true of a level with no elements.
    return (
        f"coalesce(len(list_filter({resolved.expression}, "
        f"lambda {variable}: NOT ({body}))) = 0, true)"
    )


def _template_sides(
    node: ReactionSmarts,
) -> list[tuple[str, dict[str, Any] | None, list[dict[str, Any]]]]:
    """Returns each side of a reaction SMARTS as the elements its templates must match.

    Args:
        node: The reaction SMARTS predicate.

    Returns:
        For the reactants, the agents, and the products in turn: the repeated level
        their molecules are elements of, the role condition an element must also meet
        (None for products), and one ``substructure`` per template.
    """
    reactants, agents, products = _reaction_templates(node.smarts)

    def structures(templates: list[str]) -> list[dict[str, Any]]:
        return [
            {
                "op": "substructure",
                "path": "smiles",
                "smarts": template,
                "chirality": node.chirality,
            }
            for template in templates
        ]

    def role(op: str) -> dict[str, Any]:
        return {"op": op, "path": "reaction_role", "value": {"literal": "REACTANT"}}

    return [
        ("inputs.components", role("eq"), structures(reactants)),
        ("inputs.components", role("ne"), structures(agents)),
        ("outcomes.products", None, structures(products)),
    ]


def _element_condition(
    structure: dict[str, Any], role: dict[str, Any] | None
) -> dict[str, Any]:
    """Returns what one element must satisfy: the structure, and the role if any."""
    if role is None:
        return structure
    return {"op": "and", "clauses": [structure, role]}


def _expand_reaction_smarts(node: ReactionSmarts) -> And:
    """Returns the quantifiers a reaction SMARTS stands for, one per template.

    Built from the grammar's own nodes, so each template is routed as any other
    quantifier is: a product template's ``exists`` is a structure alone, which an
    occurrence index answers, and a reactant or agent template's binds the role beside
    it and compiles over the components. ``_distinct_matches`` adds what gives each
    template a component of its own.

    Args:
        node: The reaction SMARTS predicate.

    Returns:
        A conjunction holding one ``exists`` per template.
    """
    clauses = [
        {"op": "exists", "path": path, "where": _element_condition(structure, role)}
        for path, role, structures in _template_sides(node)
        for structure in structures
    ]
    return And.model_validate({"op": "and", "clauses": clauses})


def _distinct_matches(
    node: ReactionSmarts,
    schema: Any,
    parameters: _Parameters,
    routing: _Routing,
) -> list[str]:
    """Returns the conditions giving each template on a side a molecule of its own.

    Templates can be assigned to distinct molecules exactly when every subset of them
    matches at least as many molecules between them as it holds templates (Hall's
    theorem). A subset of one is the template's own ``exists``; each larger subset is a
    count of the molecules matching any of its templates.

    Args:
        node: The reaction SMARTS predicate.
        schema: Schema the levels resolve against.
        parameters: What the compilation binds so far, appended to by the counts.
        routing: Where the elements may be read besides the projection's lists.

    Returns:
        One DuckDB condition per subset of two or more templates on one side.
    """
    conditions = []
    for path, role, structures in _template_sides(node):
        for size in range(2, len(structures) + 1):
            for subset in itertools.combinations(structures, size):
                # Counted as distinct smiles, which the projection writes canonical and
                # wherever it writes a structure ID: a molecule recorded twice, in two
                # portions or two outcomes, is still one molecule.
                count = Reduction.model_validate(
                    {
                        "reduce": "count",
                        "path": f"{path}.smiles",
                        "where": _element_condition(
                            {"op": "or", "clauses": list(subset)}, role
                        ),
                    }
                )
                reduced = _reduced(
                    count,
                    schema,
                    parameters=parameters,
                    routing=routing,
                    distinct=True,
                )
                conditions.append(f"({reduced} >= {size})")
    return conditions


def _predicate(
    node: Any,
    scope: str | None,
    schema: Any,
    parameters: _Parameters,
    depth: int,
    routing: _Routing,
) -> str:
    """Compiles one predicate node to a boolean DuckDB expression.

    An ``index`` is carried down unchanged. A condition it returns stands for one
    quantifier and composes like any other boolean: negated, it says no element matches;
    beside another clause, it narrows the same rows the rest of the query is about.

    Args:
        node: The clause to compile: a connective, a quantifier, a structure predicate,
            or a comparison against a leaf.
        scope: Bound variable the paths within are relative to, or None at the row.
        schema: Schema or struct type the paths resolve within.
        parameters: What the compilation binds so far, appended to as values are met.
        depth: How many quantifiers enclose this clause, which names their variables.
        routing: Where a quantifier may be answered besides the elements; carried
            down unchanged. See ``_Routing``.

    Returns:
        The DuckDB expression, true when the clause holds of the row or element.

    Raises:
        QueryError: If a path does not resolve, crosses a repeated level without a
            quantifier, or is compared in a way its type does not allow, or if a
            ``reaction_smarts`` sits anywhere but at the row.
    """
    if isinstance(node, ReactionSmarts):
        if scope is not None:
            raise QueryError(
                "reaction_smarts is a condition on the whole reaction, so it cannot "
                "sit inside a quantifier or an element filter"
            )
        conditions = [
            _predicate(
                _expand_reaction_smarts(node), scope, schema, parameters, depth, routing
            ),
            *_distinct_matches(node, schema, parameters, routing),
        ]
        return "(" + " AND ".join(conditions) + ")"
    if isinstance(node, And | Or):
        keyword = " AND " if isinstance(node, And) else " OR "
        clauses = list(node.clauses)
        compiled = []
        if isinstance(node, And) and scope is None:
            # Every first_commit clause of a conjunction in one semi-join, since one
            # per clause makes DuckDB build and probe a hash table for each.
            on_history = [clause for clause in clauses if _names_history(clause)]
            if on_history:
                compiled.append(
                    _history_clause(on_history, schema, parameters, routing)
                )
                clauses = [clause for clause in clauses if not _names_history(clause)]
        compiled.extend(
            _predicate(clause, scope, schema, parameters, depth, routing)
            for clause in clauses
        )
        return "(" + keyword.join(compiled) + ")"
    if isinstance(node, Not):
        inner = _predicate(node.clause, scope, schema, parameters, depth, routing)
        return f"(NOT {inner})"
    if isinstance(node, Quantifier):
        return _quantifier(node, scope, schema, parameters, depth, routing)
    if isinstance(node, StructurePredicate):
        return _structure(node, scope, schema, parameters.structures, routing.offset)
    if scope is None and _names_history(node):
        condition = _history_clause([node], schema, parameters, routing)
    else:
        resolved = resolve(node.path, schema=schema, root=scope)
        if resolved.repeated:
            raise QueryError(
                f"{node.path}: crosses a repeated level, so whether it means any or "
                "every element is unstated; wrap it in an exists or forall"
            )
        condition = _leaf(node, resolved, parameters)
    return condition


def _is_history_path(path: str) -> bool:
    """Returns whether ``path`` names a reaction's first commit."""
    return path.split(".", 1)[0] == arrivals.COLUMN


def _names_history(node: Any) -> bool:
    """Returns whether ``node`` is a leaf clause on a reaction's first commit.

    Only a comparison or a null check names one: their path is the only column they
    read, compared against a literal, so the clause reads the arrivals artifact and
    nothing else.
    """
    return isinstance(node, Comparison | NullCheck) and _is_history_path(node.path)


def _history_clause(
    clauses: list[Any], schema: Any, parameters: _Parameters, routing: _Routing
) -> str:
    """Compiles clauses on a reaction's first commit, which all have to hold.

    Args:
        clauses: Comparisons and null checks on ``first_commit`` paths.
        schema: The schema the paths resolve within, holding ``first_commit``.
        parameters: What the compilation binds so far, appended to, and marked where
            the clauses compile to a semi-join.
        routing: Where the arrivals are; see ``_Routing``.

    Returns:
        The clauses as one condition on the row. Read in place where the row carries
        the first commit already; otherwise a semi-join on ``reaction_id``, spelled
        ``IN`` for the hash semi-join DuckDB plans for it, with ``IS NOT NULL`` in the
        subquery so that a ``not`` around it never meets the NULL that makes ``NOT IN``
        answer NULL for every row.

    Raises:
        QueryError: If the corpus holds no arrivals, or a path does not resolve.
    """
    if routing.history is None:
        raise QueryError(
            f"{clauses[0].path}: this corpus holds no arrivals, so when a "
            "reaction reached ord-data cannot be asked of it"
        )
    conditions = [
        _leaf(clause, resolve(clause.path, schema=schema), parameters)
        for clause in clauses
    ]
    joined = " AND ".join(conditions)
    if routing.history_on_row:
        return f"({joined})"
    parameters.semi_joins_history = True
    # S608: both relation names are held to identifiers, and every condition is an
    # expression resolved against the schema with its values bound as parameters.
    return (
        f"{routing.table}.{pivot_levels.REACTION_ID} IN ("  # noqa: S608
        f"SELECT {pivot_levels.REACTION_ID} FROM {routing.history} "
        f"WHERE {pivot_levels.REACTION_ID} IS NOT NULL AND {joined})"
    )


def _row_paths(query: "Query") -> list["str | Reduction"]:
    """Returns what grouping, measuring, and ordering read, each reduction as written.

    An aggregated query orders by a measure's name or a group_by path, and the group_by
    paths are among these already, so its ordering adds none: a measure may be named
    first_commit.

    Args:
        query: The query being compiled.

    Returns:
        The group_by paths and measures' paths of an aggregated query, or the ordering
        keys of one that is not.
    """
    paths: list[str | Reduction] = []
    if query.aggregate is not None:
        paths.extend(query.aggregate.group_by)
        paths.extend(
            measure.path
            for measure in query.aggregate.measures
            if measure.path is not None
        )
    else:
        paths.extend(order.key for order in query.order_by)
    return paths


def _reads_history_beyond_where(query: "Query") -> bool:
    """Returns whether grouping, measuring, or ordering reads a first commit.

    Each of those needs a first commit on the row itself, which a semi-join cannot put
    there, so the query reads the arrivals joined to the reactions instead.
    """
    return any(
        isinstance(path, str) and _is_history_path(path) for path in _row_paths(query)
    )


def _reads_history_alone(query: "Query") -> bool:
    """Returns whether a query reads first commits and reaction IDs and nothing else.

    The arrivals hold one whole first commit per reaction, keyed by
    ``reaction_id`` -- what ``compile_query`` requires of ``history`` -- so such a query
    has the same answer over them as over the reactions they would be joined or
    semi-joined to, without reading the projection.

    Args:
        query: The query being compiled.

    Returns:
        Whether at least one path names a first commit, every other path is
        ``reaction_id``, every clause of ``where`` is a comparison or null check under
        ``and``, ``or``, and ``not``, and nothing is reduced or grouped over a level.
    """
    if query.aggregate is not None and query.aggregate.over is not None:
        return False
    row = _row_paths(query)
    paths = [path for path in row if isinstance(path, str)]
    if len(paths) < len(row):
        # A reduction crosses a repeated level, which only the projection holds.
        return False
    pending = [] if query.where is None else [query.where]
    while pending:
        node = pending.pop()
        if isinstance(node, And | Or):
            pending.extend(node.clauses)
        elif isinstance(node, Not):
            pending.append(node.clause)
        elif isinstance(node, Comparison | NullCheck):
            paths.append(node.path)
        else:
            return False
    return any(_is_history_path(path) for path in paths) and all(
        _is_history_path(path) or path == pivot_levels.REACTION_ID for path in paths
    )


def _scalar(
    path: str, schema: pa.Schema, what: str, root: str | None = None
) -> _Resolved:
    """Returns where a path that has to be scalar landed."""
    resolved = resolve(path, schema=schema, root=root)
    if resolved.repeated:
        raise QueryError(f"{path}: {what} needs a scalar column, not a repeated level")
    return resolved


def _check_combinable(path: str, leaf: pa.DataType, what: str) -> None:
    """Raises unless a leaf holds values the reducer or aggregate can combine.

    ``min`` and ``max`` take numbers and days; ``sum`` and ``avg`` are arithmetic,
    which the grammar keeps to numbers.

    Args:
        path: The path, named in the message.
        leaf: The type that path reaches.
        what: The reducer or aggregate asking, named in the message.

    Raises:
        QueryError: If the leaf is not a number, nor for ``min`` and ``max`` a date,
            which is what a timestamp resolves to.
    """
    if _is_numeric(leaf):
        return
    if what not in _EXTREMA:
        raise QueryError(f"{path}: {what} needs a numeric column, not {leaf}")
    if not _is_temporal(leaf):
        raise QueryError(
            f"{path}: {what} needs a numeric or temporal column, not {leaf}"
        )


def _sum(expression: str, *, integers: bool) -> str:
    """Returns a sum, cast to BIGINT where the values it adds are integers.

    DuckDB sums integers as HUGEINT, which Arrow carries as ``decimal128(38, 0)`` and
    Python reads as a ``Decimal``, so a sum of counts would otherwise come back as a
    different kind of number from the counts it adds. A sum of floating-point values is
    a DOUBLE already.

    Args:
        expression: The sum, over rows or over a list.
        integers: Whether the values it adds are integers.

    Returns:
        The expression, cast where it adds integers.
    """
    # BIGINT overflows only past 2**63, which no sum here approaches: it adds counts,
    # bounded by the elements a corpus holds, or 32-bit leaves and sums of them, which
    # would take 2**32 leaves at their maximum to reach it. Past it the cast raises.
    return f"CAST({expression} AS BIGINT)" if integers else expression


def _reduced_element(reduction: Reduction) -> tuple[Any, tuple[str, ...], Any]:
    """Returns the level a reduction's elements come from, and the descent past it.

    Args:
        reduction: What to reduce, and how.

    Returns:
        The level, the segments from its element down to the reduced value, and that
        element's type.

    Raises:
        QueryError: If no repeated level covers the path, which leaves a ``where``
            nothing to bind its paths to.
    """
    reached = pivot_levels.reach(reduction.path)
    if reached is None:
        raise QueryError(
            f"{reduction.path}: a reduction's where selects among the elements of a "
            "repeated level, and this path crosses none this grammar names"
        )
    level, remainder, _ = reached
    return level, remainder, level.element_type


def _descended(element: str, element_type: Any, remainder: tuple[str, ...]) -> str:
    """Returns the expression reaching a reduced value from the element bound to it.

    Resolved as any other path is, so a timestamp it reaches is read as its day here
    too.

    Args:
        element: The bound element, or the expression reading it.
        element_type: That element's type.
        remainder: The segments from the element down to the value; none where the
            value is the element itself.

    Returns:
        The DuckDB expression.
    """
    if not remainder:
        return element
    return resolve(".".join(remainder), schema=element_type, root=element).expression


def _pivoted_reduction(
    reduction: Reduction,
    table: str,
    parameters: _Parameters,
    routing: "_Routing",
    *,
    distinct: bool = False,
) -> str | None:
    """Returns the reduction as an aggregate over a pivot, where one covers the path.

    Reading the elements as rows costs a scan of the narrow pivot rather than a walk of
    the nested lists the projection holds, which over a corpus ranking is the cost of
    reading ``reaction_id`` alone, so the reduction itself becomes free.

    Args:
        reduction: What to reduce, and how.
        table: The relation of reactions the subquery correlates to.
        parameters: What the compilation binds so far, appended to as values are met.
        routing: Where a filter's own clauses may be answered. See ``_Routing``.
        distinct: Whether to reduce each value once; see ``_reduced``.

    Returns:
        A correlated scalar subquery over the pivot, or None where no pivot covers the
        path and the projection has to answer it.
    """
    if routing.pivot is None:
        return None
    reached = pivot_levels.reach(reduction.path)
    if reached is None:
        return None
    level, remainder, _ = reached
    relation = routing.pivot(level.path)
    if relation is None:
        return None
    column = _descended(
        f"{_REDUCTION_ALIAS}.{pivot_levels.ELEMENT}", level.element_type, remainder
    )
    condition = (
        f"{_REDUCTION_ALIAS}.{pivot_levels.REACTION_ID} = "
        f"{table}.{pivot_levels.REACTION_ID}"
    )
    if reduction.where is not None:
        condition += " AND " + _predicate(
            reduction.where,
            f"{_REDUCTION_ALIAS}.{pivot_levels.ELEMENT}",
            level.element_type,
            parameters,
            1,
            dataclasses.replace(
                routing, offset=f"{_REDUCTION_ALIAS}.{STRUCTURE_OFFSET}"
            ),
        )
    argument = f"DISTINCT {column}" if distinct else column
    return (
        f"(SELECT {_AGGREGATES[reduction.reduce]}({argument}) "  # noqa: S608
        f"FROM {relation} AS {_REDUCTION_ALIAS} WHERE {condition})"
    )


def _filtered_elements(
    reduction: Reduction,
    schema: pa.Schema,
    parameters: _Parameters,
    routing: "_Routing",
) -> str:
    """Returns the projection's list of reduced values, narrowed to matching elements.

    Args:
        reduction: What to reduce, and how. Its ``where`` is compiled here.
        schema: Schema the level's own path resolves against.
        parameters: What the compilation binds so far, appended to as values are met.
        routing: Where a filter's own clauses may be answered. See ``_Routing``.

    Returns:
        A DuckDB list expression holding the values the reducer combines.
    """
    level, remainder, element_type = _reduced_element(reduction)
    elements = resolve(level.path, schema=schema)
    body = _predicate(
        reduction.where,
        _REDUCTION_ALIAS,
        element_type,
        parameters,
        1,
        routing,
    )
    expression = (
        f"list_filter({elements.expression}, lambda {_REDUCTION_ALIAS}: {body})"
    )
    if not remainder:
        return expression
    descended = _descended("x", element_type, remainder)
    return f"list_transform({expression}, lambda x: {descended})"


def _reduced(
    reduction: Reduction,
    schema: pa.Schema,
    *,
    parameters: _Parameters | None = None,
    routing: "_Routing | None" = None,
    distinct: bool = False,
) -> str:
    """Returns the expression reducing a repeated path to one value per reaction.

    Args:
        reduction: What to reduce, and how.
        schema: Schema the path resolves against.
        parameters: What the compilation binds so far, appended to as a ``where``
            meets values; a fresh collection where the caller compiles no filter.
        routing: Where the elements may be read besides the projection's lists, and
            the relation a pivoted reduction correlates to. See ``_Routing``.
        distinct: Whether a ``count`` counts each value once rather than each element
            holding one. The grammar has no spelling for it; ``_distinct_matches``
            passes it.

    Returns:
        A DuckDB expression yielding one scalar per reaction. An arithmetic reducer
        yields NULL for a reaction holding no elements under that path; ``count``
        yields zero there. A ``sum`` of integers is a BIGINT; see ``_sum``.

    Raises:
        QueryError: If the path is already scalar, which needs no reduction (accepting
            one would give the same query two spellings), if an arithmetic reducer
            reaches a leaf it cannot combine (see ``_check_combinable``), or if a
            ``where`` quantifies over a level of its own.
        ValueError: If ``distinct`` is asked of a reducer other than ``count``.
    """
    if distinct and reduction.reduce != "count":
        raise ValueError(f"distinct applies to count, not {reduction.reduce}")
    collected = _Parameters() if parameters is None else parameters
    where_to_look = _Routing(TABLE) if routing is None else routing
    resolved = resolve(reduction.path, schema=schema)
    if not resolved.repeated:
        raise QueryError(
            f"{reduction.path}: {reduction.reduce} reduces a repeated level, and this "
            f"path is already scalar; order by the path itself"
        )
    if reduction.reduce in _ARITHMETIC:
        _check_combinable(reduction.path, resolved.type, reduction.reduce)
    if reduction.where is not None:
        level, _, _ = _reduced_element(reduction)
        _refuse_quantified(reduction.where, level.path, "a reduction's where")
    reduced = _pivoted_reduction(
        reduction, where_to_look.table, collected, where_to_look, distinct=distinct
    )
    if reduced is None:
        expression = (
            resolved.expression
            if reduction.where is None
            else _filtered_elements(reduction, schema, collected, where_to_look)
        )
        reducer = _DISTINCT_COUNT if distinct else _REDUCERS[reduction.reduce]
        reduced = reducer.format(expression=expression)
    if reduction.reduce == "sum":
        return _sum(reduced, integers=pa.types.is_integer(resolved.type))
    return reduced


def _reduced_type(reduction: Reduction, schema: pa.Schema) -> pa.DataType:
    """Returns the type a reduction yields for each reaction.

    Args:
        reduction: The reduction, whose path ``_reduced`` has already resolved.
        schema: Schema its path resolves against.

    Returns:
        An integer for a ``count``, whatever it counts, and for a ``sum`` of integers;
        a double for an ``avg`` and for a ``sum`` of floating-point values; and the
        leaf's resolved type for a ``min`` or ``max``, which is a date where the leaf
        is a date or a timestamp.
    """
    if reduction.reduce == "count":
        return pa.int64()
    if reduction.reduce == "avg":
        return pa.float64()
    leaf = resolve(reduction.path, schema=schema).type
    if reduction.reduce == "sum":
        return pa.int64() if pa.types.is_integer(leaf) else pa.float64()
    return leaf


def _measure(
    measure: Measure,
    schema: pa.Schema,
    element: str | None = None,
    *,
    parameters: _Parameters | None = None,
    routing: "_Routing | None" = None,
) -> str:
    """Returns the aggregate a measure selects.

    Args:
        measure: The measure being compiled.
        schema: Schema its path resolves against.
        element: The bound element paths are relative to, for an aggregate over a
            repeated level; None where the rows are reactions. A ``Reduction`` needs
            none, since a level's elements hold no list to reduce.
        parameters: What the compilation binds so far, appended to as a reduction's
            ``where`` meets values.
        routing: Where a reduction's elements may be read besides the projection's
            lists. See ``_Routing``.

    Returns:
        The measure's aggregate: over ``*`` for a bare count, over a reduced expression
        where the path crosses a repeated level, and over the resolved column
        otherwise, prefixed with ``DISTINCT`` for ``count_distinct``. A ``sum`` of
        integers is a BIGINT; see ``_sum``.

    Raises:
        QueryError: If the path cannot be meant as this measure's argument.
    """
    if measure.path is None:
        return f"{_AGGREGATES[measure.fn]}(*)"
    if isinstance(measure.path, Reduction):
        if element is not None:
            raise QueryError(
                f"{measure.path.path}: a reduction reads a reaction's own elements, "
                "and this aggregate's rows are already elements"
            )
        argument = _reduced(
            measure.path, schema, parameters=parameters, routing=routing
        )
        reduced = _reduced_type(measure.path, schema)
        if measure.fn in _ARITHMETIC:
            # A min of days is a day, which a sum over reactions cannot add.
            _check_combinable(measure.path.path, reduced, measure.fn)
        integers = pa.types.is_integer(reduced)
    elif element is not None and measure.path == pivot_levels.REACTION_ID:
        # The one path a pivot row carries outside its element, and what makes a count
        # of elements answerable as a count of reactions.
        if measure.fn in _ARITHMETIC:
            _check_combinable(measure.path, pa.string(), measure.fn)
        argument = f"{element}.{pivot_levels.REACTION_ID}"
        integers = False
    else:
        resolved = _scalar(
            measure.path,
            schema,
            measure.fn,
            None if element is None else f"{element}.{pivot_levels.ELEMENT}",
        )
        if measure.fn in _ARITHMETIC:
            _check_combinable(measure.path, resolved.type, measure.fn)
        argument = resolved.expression
        integers = pa.types.is_integer(resolved.type)
    if measure.fn == "count_distinct":
        argument = f"DISTINCT {argument}"
    aggregate = f"{_AGGREGATES[measure.fn]}({argument})"
    return _sum(aggregate, integers=integers) if measure.fn == "sum" else aggregate


def _refuse_quantified(
    node: "Predicate", over: str | None, what: str = "aggregate.where"
) -> None:
    """Raises where an element filter tries to bind elements of its own.

    A pivot carries an element's non-repeated fields and drops the rest, so a quantifier
    here resolves against a type missing the level it names and fails saying the field
    does not exist -- which is confusing where the field plainly does, one level up in
    the projection. Said once, here, in terms of what the rows are. Refused whichever
    route reads the elements, so that a filter compiling at all does not depend on
    whether the corpus holds the pivot.

    Args:
        node: The element filter, or a clause within it.
        over: The level whose elements are filtered, named in the message.
        what: The clause doing the filtering, named in the message.

    Raises:
        QueryError: If the filter quantifies over anything.
    """
    if isinstance(node, Quantifier):
        raise QueryError(
            f"{node.path}: {what} selects among the elements of {over}, and "
            "a pivot carries their non-repeated fields only, so there is no level "
            "here to quantify over; a condition on the reaction is the query's own "
            "where"
        )
    for clause in getattr(node, "clauses", []):
        _refuse_quantified(clause, over, what)
    inner = getattr(node, "clause", None)
    if inner is not None:
        _refuse_quantified(inner, over, what)


def _element_relation(
    query: Query, table: str, pivot: PivotIndex | None
) -> tuple[str, str, pa.DataType] | None:
    """Returns the relation an aggregate's rows come from, where they are not reactions.

    Args:
        query: The query being compiled.
        table: The relation of reactions, named in the message where the level is not
            one this grammar can group over.
        pivot: Pivoted levels; the only relation of elements there is.

    Returns:
        ``(alias, relation, element type)`` for an ``aggregate.over``, or None where the
        rows are reactions.

    Raises:
        QueryError: If the path names no repeated level, or no pivot covers it. There
            is no fallback: reaching the elements without one means ``UNNEST`` in a
            ``FROM`` clause, far costlier for the same answer and the one spelling this
            grammar exists to make unwritable.
    """
    if query.aggregate is None or query.aggregate.over is None:
        return None
    over = query.aggregate.over
    reached = pivot_levels.reach(over)
    if reached is None:
        raise QueryError(
            f"{over}: aggregate.over names a repeated level to group the elements of, "
            f"and this reaches no such level of {table}"
        )
    level, remainder, element_type = reached
    if remainder:
        # reach() descends singular fields past a level, which a quantifier wants and
        # this cannot use: the rows would be that struct, and group_by paths relative to
        # it would silently mean something narrower than the level named.
        raise QueryError(
            f"{over}: aggregate.over names the level itself, and this descends past "
            f"{level.path} into {'.'.join(remainder)}"
        )
    relation = None if pivot is None else pivot(level.path)
    if relation is None:
        raise QueryError(
            f"{over}: grouping elements reads the pivot artifact for {level.path}, "
            "which this corpus does not hold"
        )
    return "x0", relation, element_type


def compile_query(
    query: Query,
    *,
    schema: pa.Schema = SCHEMA,
    table: str = TABLE,
    index: ElementIndex | None = None,
    pivot: PivotIndex | None = None,
    history: str | None = HISTORY_TABLE,
    max_rows: int | None = None,
) -> Compiled:
    """Compiles a query to DuckDB SQL over the projection.

    Args:
        query: The query to compile.
        schema: Schema to resolve paths against; ``SCHEMA`` by default.
        table: Relation name to read. Held to an identifier, because it reaches the SQL
            as text: a caller passing ``"reactions, range(1000000000)"`` would otherwise
            get a cross join the ``Query`` never asked for, and the single-relation cost
            bound this grammar exists to provide would hold only by convention.
        index: An element index to spend where it can answer a quantifier; see
            ``ElementIndex``. Without one, every quantifier compiles to a filter over
            the elements, which is what the projection alone can answer.
        pivot: Pivoted levels to spend where they can answer a quantifier; see
            ``PivotIndex``. Consulted after ``index``, and for ``forall`` as well as
            ``exists``.
        history: Relation holding each reaction's first commit, keyed by
            ``reaction_id``; ``HISTORY_TABLE`` by default. It has to hold one row for
            each reaction in ``table`` and no other, with no field of ``first_commit``
            NULL: a ``not`` over a NULL holds of the reaction through a semi-join and
            not on a row carrying it, so the routes would disagree. Read only by a query
            naming ``first_commit``: one reading nothing besides ``reaction_id`` reads
            it alone; otherwise a filter on it is a semi-join, and grouping, measuring,
            or ordering by it joins it to ``table``. None refuses such a query.
        max_rows: Most rows the SQL may return, applied whether or not the query asked
            for a limit and clamping one that asks for more. The grammar leaves
            ``limit`` optional, and a query without one returns every matching
            reaction -- potentially the whole corpus, materialized in whatever process
            is executing. A caller serving queries it did not write wants this
            set; None leaves the query's own limit, or none, exactly as stated. It
            bounds an aggregated query's *groups*, where a truncated answer is an
            arbitrary part of a distribution rather than a sample of the matching
            reactions; ``Corpus.search`` says so when one comes back full.

    Returns:
        The SQL, the structure predicates the caller evaluates and binds as bitmaps,
        the literal values the caller binds as they are, and how the SQL reads
        ``history``.

    Raises:
        QueryError: If ``table`` is not an identifier, or if any path, operator, or
            ordering key cannot be meant against the schema.
        ValueError: If ``max_rows`` is less than one, which is a bound no query can
            satisfy rather than a small one.
    """
    if not _NAME.match(table):
        raise QueryError(f"table is not an identifier: {table!r}")
    if history is not None and not _NAME.match(history):
        raise QueryError(f"history is not an identifier: {history!r}")
    if max_rows is not None and max_rows < 1:
        # Zero compiles to a LIMIT no query can satisfy and a negative one to SQL
        # DuckDB refuses at execution, both of them far from whoever passed it.
        raise ValueError(
            f"max_rows is {max_rows}, which no query can return; leave it unset to "
            "bound nothing"
        )
    parameters = _Parameters()
    element = _element_relation(query, table, pivot)
    # A query reading nothing but first commits and reaction IDs reads the arrivals by
    # themselves. Otherwise grouping, measuring, or ordering by a first commit needs it
    # on the row, so the query reads the arrivals joined to the reactions; a filter on
    # one is a semi-join, and every other query reads the reactions alone.
    alone = history is not None and _reads_history_alone(query)
    joined = not alone and element is None and _reads_history_beyond_where(query)
    if joined and history is None:
        raise QueryError(
            "this corpus holds no arrivals, so when a reaction reached ord-data "
            "cannot be asked of it"
        )
    routing = _Routing(
        table, index, pivot, history=history, history_on_row=alone or joined
    )
    if query.aggregate:
        alias = None if element is None else element[0]
        element_schema = schema if element is None else element[2]
        groups = [
            _scalar(
                path,
                element_schema,
                "group_by",
                None if alias is None else f"{alias}.{pivot_levels.ELEMENT}",
            ).expression
            for path in query.aggregate.group_by
        ]
        # Aliased as the whole path, because DuckDB names an unaliased column after its
        # last segment: conditions.stirring.type and conditions.temperature.control.type
        # would both come back as type. Over a level's elements the alias is the path as
        # written, relative to the element, rather than the expression reading it.
        selected = [
            f"{expression} AS {_quoted(path)}"
            for path, expression in zip(query.aggregate.group_by, groups, strict=True)
        ]
        for measure in query.aggregate.measures:
            aggregate = _measure(
                measure,
                element_schema,
                alias,
                parameters=parameters,
                routing=routing,
            )
            selected.append(f"{aggregate} AS {_quoted(measure.name)}")
        names = {measure.name for measure in query.aggregate.measures}
        # Each group_by path's expression as the SELECT spells it, which over a level's
        # elements reads from the element rather than from a reaction column.
        grouped = dict(zip(query.aggregate.group_by, groups, strict=True))
        orderable = names | set(query.aggregate.group_by)
    else:
        selected = ["reaction_id"]
        orderable = None
    # S608: assembling SQL is this function's purpose. Every fragment in `selected` is
    # an expression resolved against the schema, aliased by a group_by path that
    # resolved there too or by a measure name held to an identifier shape, each quoted;
    # `table` and `history` are held to identifiers, and every model-supplied value
    # reached the string as a bound parameter.
    if element is not None:
        source = f"{element[1]} AS {element[0]}"
    elif alone:
        assert history is not None  # alone is set only where history is given.
        source = history
    elif joined:
        source = f"{table} JOIN {history} USING ({pivot_levels.REACTION_ID})"
    else:
        source = table
    sql = f"SELECT {', '.join(selected)} FROM {source}"  # noqa: S608
    conditions = []
    if element is not None and query.aggregate is not None:
        if query.aggregate.where is not None:
            _refuse_quantified(query.aggregate.where, query.aggregate.over)
            conditions.append(
                _predicate(
                    query.aggregate.where,
                    f"{element[0]}.{pivot_levels.ELEMENT}",
                    element[2],
                    parameters,
                    1,
                    dataclasses.replace(
                        routing, offset=f"{element[0]}.{STRUCTURE_OFFSET}"
                    ),
                )
            )
    if query.where is not None:
        condition = _predicate(
            query.where,
            None,
            schema,
            parameters,
            # Past the alias this aggregate's own relation took, so a quantifier inside
            # does not bind its variable to the elements being grouped.
            0 if element is None else 1,
            routing,
        )
        if element is not None:
            # ``where`` selects reactions whatever the rows are, so over a relation of
            # elements it is a semi-join back to them rather than a filter here: the
            # predicate is written against reaction columns, which a pivot row does not
            # carry.
            condition = (
                f"EXISTS (SELECT 1 FROM {table} WHERE "  # noqa: S608
                f"{table}.{pivot_levels.REACTION_ID} = "
                f"{element[0]}.{pivot_levels.REACTION_ID} AND {condition})"
            )
        conditions.append(condition)
    if conditions:
        sql += " WHERE " + " AND ".join(conditions)
    if query.aggregate and groups:
        sql += " GROUP BY " + ", ".join(str(index + 1) for index in range(len(groups)))
    if query.order_by:
        keys = []
        for order in query.order_by:
            if isinstance(order.key, Reduction):
                if orderable is not None:
                    # After grouping there is no reaction left to reduce over: the
                    # reduction is one input to a measure, not a key beside it.
                    raise QueryError(
                        "an aggregated query orders by a measure name or a group_by "
                        "path; reduce inside a measure instead"
                    )
                key = _reduced(
                    order.key,
                    schema,
                    parameters=parameters,
                    routing=routing,
                )
            elif orderable is None:
                key = _scalar(order.key, schema, "order_by").expression
            elif order.key in orderable:
                # Quoted as the SELECT aliased it: bare, DuckDB reads a measure named
                # order as a keyword and one named true as a constant.
                key = _quoted(order.key) if order.key in names else grouped[order.key]
            else:
                raise QueryError(
                    f"{order.key}: an aggregated query orders by a measure name or a "
                    f"group_by path, and this is neither"
                )
            keys.append(f"{key} DESC" if order.descending else key)
        sql += " ORDER BY " + ", ".join(keys)
    if max_rows is None:
        limit = query.limit
    elif query.limit is None:
        limit = max_rows
    else:
        limit = min(query.limit, max_rows)
    if limit is not None:
        sql += f" LIMIT {limit}"
    history_route: HistoryRoute | None
    if alone:
        history_route = "alone"
    elif joined:
        history_route = "joined"
    elif parameters.semi_joins_history:
        history_route = "semi-joined"
    else:
        history_route = None
    return Compiled(
        sql,
        tuple(parameters.structures),
        limit,
        dict(parameters.literals),
        history_route,
    )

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

"""Tests for ord_schema.search.query."""

import datetime
import json
import re
import typing
import warnings

import duckdb
import pyarrow as pa
import pytest
from pydantic import ValidationError
from rdkit import Chem

from ord_schema.artifacts import pivot, projection
from ord_schema.search import query, sql


def _compile(payload, **kwargs):
    return query.compile_query(query.Query.model_validate(payload), **kwargs)


def _run(compiled, parameters=None):
    """Executes a compiled query against an empty projection, proving it is runnable."""
    connection = duckdb.connect()
    connection.register(query.TABLE, query.SCHEMA.empty_table())
    try:
        bound = dict(compiled.literals) | (parameters or {})
        return connection.execute(compiled.sql, bound).fetchall()
    finally:
        connection.close()


# Path resolution


def test_a_scalar_path_reaches_a_leaf():
    resolved = query.resolve("conditions.temperature.setpoint_kelvin")
    assert resolved.expression == "conditions.temperature.setpoint_kelvin"
    assert not resolved.repeated


def test_a_map_becomes_a_list_of_its_values():
    resolved = query.resolve("inputs.components")
    assert resolved.expression == (
        "flatten(list_transform(map_values(inputs), lambda x: x.components))"
    )
    assert resolved.repeated


def test_a_path_through_two_repeated_levels_flattens_once_each():
    resolved = query.resolve("outcomes.products.measurements")
    assert resolved.repeated
    assert resolved.expression.count("flatten") == 2


def test_an_unknown_field_suggests_a_near_one():
    with pytest.raises(query.QueryError, match="did you mean 'temperature'"):
        query.resolve("conditions.temprature.setpoint_kelvin")


def test_an_unknown_field_with_no_near_match_still_names_the_path():
    with pytest.raises(query.QueryError, match="no field named 'zzz'"):
        query.resolve("conditions.zzz")


def test_descending_into_a_leaf_is_refused():
    with pytest.raises(query.QueryError, match="no fields to descend into"):
        query.resolve("reaction_id.nope")


# Compilation


def test_a_comparison_compiles_to_a_scalar_test():
    compiled = _compile(
        {
            "where": {
                "op": "gt",
                "path": "conditions.temperature.setpoint_kelvin",
                "value": {"literal": 300.0},
            }
        }
    )
    assert compiled.sql == (
        "SELECT reaction_id FROM reactions "
        "WHERE conditions.temperature.setpoint_kelvin > $literal_0"
    )
    assert compiled.literals == {"literal_0": 300.0}


def test_exists_compiles_to_a_list_lambda_never_to_unnest():
    # The whole reason the model does not write SQL: the fast idiom is the only one the
    # compiler can emit, so the UNNEST cliff is unreachable rather than discouraged.
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {"op": "eq", "path": "smiles", "value": {"literal": "CCO"}},
            }
        }
    )
    assert "list_filter" in compiled.sql
    assert "UNNEST" not in compiled.sql.upper()
    sql.validate(compiled.sql, parameters=compiled.literals)


def test_forall_is_the_negation_of_a_counterexample():
    compiled = _compile(
        {
            "where": {
                "op": "forall",
                "path": "outcomes.products",
                "where": {"op": "not_null", "path": "smiles"},
            }
        }
    )
    assert "NOT (" in compiled.sql
    # Vacuously true of a level with no elements, which the projection writes as NULL,
    # so the count comparison is folded to what an absent level means rather than left
    # to answer neither way.
    assert compiled.sql.endswith(")) = 0, true)")


def test_a_nested_quantifier_binds_its_own_element():
    # The bug this pins: an inner path resolved against the row instead of the bound
    # element silently reads the reaction's own column and answers the wrong question.
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "exists",
                    "path": "identifiers",
                    "where": {
                        "op": "eq",
                        "path": "value",
                        "value": {"literal": "THF"},
                    },
                },
            }
        }
    )
    assert "e0.identifiers" in compiled.sql
    assert "e1.value" in compiled.sql


def test_co_membership_and_mere_co_occurrence_compile_differently():
    both = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "and",
                    "clauses": [
                        {"op": "eq", "path": "smiles", "value": {"literal": "CCO"}},
                        {
                            "op": "eq",
                            "path": "reaction_role",
                            "value": {"literal": "SOLVENT"},
                        },
                    ],
                },
            }
        }
    )
    either = _compile(
        {
            "where": {
                "op": "and",
                "clauses": [
                    {
                        "op": "exists",
                        "path": "inputs.components",
                        "where": {
                            "op": "eq",
                            "path": "smiles",
                            "value": {"literal": "CCO"},
                        },
                    },
                    {
                        "op": "exists",
                        "path": "inputs.components",
                        "where": {
                            "op": "eq",
                            "path": "reaction_role",
                            "value": {"literal": "SOLVENT"},
                        },
                    },
                ],
            }
        }
    )
    assert both.sql != either.sql
    assert both.sql.count("list_filter") == 1
    assert either.sql.count("list_filter") == 2


@pytest.mark.parametrize(
    ("op", "path", "suggested"),
    [
        ("eq", "smiles", "smiles"),
        ("ne", "inputs.components.smiles", "inputs.components.smiles"),
        ("contains", "name", "smiles"),
    ],
)
def test_a_compound_is_never_a_comparison_s_value(op, path, suggested):
    # Equal spellings are not what makes two compounds the same, so the refusal names
    # the predicate that asks the question -- a model repairing its query from the
    # message alone would otherwise rewrite the name as a literal and match nothing.
    with pytest.raises(ValidationError) as raised:
        query.Query.model_validate(
            {"where": {"op": op, "path": path, "value": {"compound": "thf"}}}
        )
    message = str(raised.value)
    assert "never a compound" in message
    assert (
        f'{{"op": "same_compound", "path": "{suggested}", "compound": "thf"}}'
        in message
    )


def test_the_dataset_a_reaction_came_from_is_queryable():
    # Not a projection column -- a projection names its dataset only in its footer --
    # so the relation a query reads carries it beside the projection's own columns.
    assert query.resolve("dataset_id").type == pa.string()
    compiled = _compile(
        {
            "where": {
                "op": "eq",
                "path": "dataset_id",
                "value": {"literal": "ord_dataset-aa"},
            }
        }
    )
    assert (
        compiled.sql
        == "SELECT reaction_id FROM reactions WHERE dataset_id = $literal_0"
    )
    assert _run(compiled) == []


def test_a_string_literal_carrying_a_quote_cannot_close_it():
    compiled = _compile(
        {
            "where": {
                "op": "eq",
                "path": "reaction_id",
                "value": {"literal": "'; DROP TABLE reactions; --"},
            }
        }
    )
    assert "DROP" not in compiled.sql
    assert list(compiled.literals.values()) == ["'; DROP TABLE reactions; --"]
    assert _run(compiled) == []


_DATES = pa.schema([pa.field("reaction_id", pa.string()), pa.field("day", pa.date32())])


@pytest.mark.parametrize(
    ("path", "literal", "bound", "schema"),
    [
        ("conditions.temperature.setpoint_kelvin", 300.5, 300.5, projection.SCHEMA),
        ("conditions.temperature.setpoint_kelvin", 300, 300, projection.SCHEMA),
        ("conditions.conditions_are_dynamic", True, True, projection.SCHEMA),
        (
            "provenance.record_created.time.timestamp",
            "2025-01-01",
            datetime.date(2025, 1, 1),
            projection.SCHEMA,
        ),
        ("day", "2025-01-01", datetime.date(2025, 1, 1), _DATES),
    ],
)
def test_every_literal_is_bound_as_a_value_of_its_own_type(
    path, literal, bound, schema
):
    # A number, a boolean, or a day spelled into the SQL is one more place the
    # model's input becomes the statement's text; bound, it never is.
    compiled = query.compile_query(
        query.Query.model_validate(
            {"where": {"op": "eq", "path": path, "value": {"literal": literal}}}
        ),
        schema=schema,
    )
    assert list(compiled.literals.values()) == [bound]
    assert type(next(iter(compiled.literals.values()))) is type(bound)
    assert str(literal) not in compiled.sql
    assert "300" not in compiled.sql
    assert "TRUE" not in compiled.sql


def test_a_pivot_that_declines_leaves_no_literal_behind():
    # The role compiles against the pivot first, and the nested level then fails to
    # resolve there, so the pivot declines and the elements compile the body again. A
    # literal the abandoned attempt bound would be one the SQL never names, which DuckDB
    # refuses as an excess parameter.
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "and",
                    "clauses": [
                        {
                            "op": "eq",
                            "path": "reaction_role",
                            "value": {"literal": "SOLVENT"},
                        },
                        {
                            "op": "exists",
                            "path": "identifiers",
                            "where": {
                                "op": "eq",
                                "path": "value",
                                "value": {"literal": "x"},
                            },
                        },
                    ],
                },
            }
        },
        pivot=lambda path: "pivoted" if path == "inputs.components" else None,
    )
    assert "pivoted" not in compiled.sql
    assert list(compiled.literals.values()) == ["SOLVENT", "x"]
    assert _run(compiled) == []


# Aggregation


def test_an_aggregate_groups_and_measures():
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["conditions.stirring.type"],
                "measures": [
                    {
                        "fn": "avg",
                        "path": "conditions.temperature.setpoint_kelvin",
                        "name": "mean_k",
                    },
                    {"fn": "count", "name": "n"},
                ],
            },
            "order_by": [{"key": "mean_k", "descending": True}],
            "limit": 5,
        }
    )
    assert compiled.sql == (
        'SELECT conditions.stirring.type AS "conditions.stirring.type", '
        'avg(conditions.temperature.setpoint_kelvin) AS "mean_k", count(*) AS "n" '
        'FROM reactions GROUP BY 1 ORDER BY "mean_k" DESC LIMIT 5'
    )
    assert _run(compiled) == []


def test_a_group_by_column_is_named_by_its_whole_path():
    # DuckDB names an unaliased column after its last segment, so these two would both
    # come back as type, and a reader by name would get one of them.
    compiled = _compile(
        {
            "aggregate": {
                "group_by": [
                    "conditions.temperature.control.type",
                    "conditions.stirring.type",
                ],
                "measures": [{"fn": "count", "name": "n"}],
            },
            "order_by": [{"key": "conditions.stirring.type", "descending": True}],
        }
    )
    assert compiled.sql == (
        "SELECT conditions.temperature.control.type AS "
        '"conditions.temperature.control.type", '
        'conditions.stirring.type AS "conditions.stirring.type", count(*) AS "n" '
        "FROM reactions GROUP BY 1, 2 ORDER BY conditions.stirring.type DESC"
    )
    sql.validate(compiled.sql, parameters=compiled.literals)
    assert _run(compiled) == []


def test_a_quoted_identifier_doubles_a_double_quote_inside_it():
    # So an alias stays one identifier whatever name the caller's schema gives a field.
    assert query._quoted('a"b') == '"a""b"'


def test_count_distinct_counts_distinctly():
    compiled = _compile(
        {
            "aggregate": {
                "measures": [
                    {"fn": "count_distinct", "path": "provenance.doi", "name": "dois"}
                ]
            }
        }
    )
    assert "count(DISTINCT provenance.doi)" in compiled.sql


@pytest.mark.parametrize(
    ("aggregate", "repeated"),
    [
        # A group_by path given twice.
        (
            {
                "group_by": ["dataset_id", "dataset_id"],
                "measures": [{"fn": "count", "name": "n"}],
            },
            "group_by path 'dataset_id' repeats the group_by path 'dataset_id'",
        ),
        # Two measures with one name.
        (
            {
                "group_by": ["dataset_id"],
                "measures": [
                    {"fn": "count", "name": "n"},
                    {"fn": "count_distinct", "path": "provenance.doi", "name": "n"},
                ],
            },
            "measure 'n' repeats the measure 'n'",
        ),
        # A measure named as a group_by path.
        (
            {
                "group_by": ["dataset_id"],
                "measures": [{"fn": "count", "name": "dataset_id"}],
            },
            "measure 'dataset_id' repeats the group_by path 'dataset_id'",
        ),
        # DuckDB compares identifiers without regard to case, so an ordering naming one
        # of these can sort by the other.
        (
            {
                "measures": [
                    {"fn": "count", "name": "n"},
                    {"fn": "count_distinct", "path": "provenance.doi", "name": "N"},
                ],
            },
            "measure 'N' repeats the measure 'n' (names compare without regard to "
            "case)",
        ),
        (
            {
                "group_by": ["dataset_id"],
                "measures": [{"fn": "count", "name": "Dataset_ID"}],
            },
            "measure 'Dataset_ID' repeats the group_by path 'dataset_id'",
        ),
    ],
)
def test_each_output_column_of_an_aggregate_needs_its_own_name(aggregate, repeated):
    # Each is one column of the result, so a reader by name, or an ordering naming a
    # measure, would reach one of the two and lose the other. Raised as a ValueError,
    # which is what a caller of Corpus.search and the translation loop both catch.
    with pytest.raises(ValueError, match="output column needs its own name") as raised:
        query.Query.model_validate({"aggregate": aggregate})
    assert repeated in str(raised.value)


def test_a_measure_may_share_a_group_by_path_s_last_segment():
    # The group_by column is named by the whole path, so a measure called type names a
    # column of its own.
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["conditions.stirring.type"],
                "measures": [{"fn": "count", "name": "type"}],
            },
            "order_by": [{"key": "type", "descending": True}],
        }
    )
    assert compiled.sql.endswith('ORDER BY "type" DESC')
    assert _run(compiled) == []


@pytest.mark.parametrize(
    "name", ["at", "order", "group", "select", "from", "desc", "null", "true", "Order"]
)
def test_a_measure_named_by_a_keyword_is_still_a_name(name):
    # Bare in an ORDER BY, DuckDB reads these as keywords: most fail to parse or bind,
    # and ``true`` orders by the constant rather than by the measure.
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["dataset_id"],
                "measures": [{"fn": "count", "name": name}],
            },
            "order_by": [{"key": name, "descending": True}],
        }
    )
    assert f'count(*) AS "{name}"' in compiled.sql
    assert compiled.sql.endswith(f'ORDER BY "{name}" DESC')
    sql.validate(compiled.sql, parameters=compiled.literals)
    assert _run(compiled) == []


@pytest.mark.parametrize("descending", [False, True])
def test_a_measure_named_true_orders_by_the_measure(descending):
    # Bare, ORDER BY true sorts by the constant, which parses, runs, and returns the
    # groups in whatever order the aggregate left them. Enough groups, inserted out of
    # order, that the order they come back in is not the sorted one by chance.
    sizes = [3, 1, 6, 4, 2, 5]
    rows = [
        {"reaction_id": f"r{size}-{index}", "dataset_id": f"d{size}"}
        for size in sizes
        for index in range(size)
    ]
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["dataset_id"],
                "measures": [{"fn": "count", "name": "true"}],
            },
            "order_by": [{"key": "true", "descending": descending}],
        }
    )
    connection = duckdb.connect()
    connection.register(query.TABLE, pa.Table.from_pylist(rows, schema=query.SCHEMA))
    try:
        counts = [row[1] for row in connection.execute(compiled.sql).fetchall()]
    finally:
        connection.close()
    assert counts == sorted(sizes, reverse=descending)


# Refusals


@pytest.mark.parametrize(
    ("payload", "match"),
    [
        # The refusal that has no SQL equivalent: UNNEST would silently mean "any".
        (
            {
                "where": {
                    "op": "eq",
                    "path": "inputs.components.smiles",
                    "value": {"literal": "CCO"},
                }
            },
            "crosses a repeated level",
        ),
        (
            {
                "where": {
                    "op": "exists",
                    "path": "reaction_id",
                    "where": {"op": "not_null", "path": "reaction_id"},
                }
            },
            "needs a repeated level",
        ),
        (
            {
                "where": {
                    "op": "gt",
                    "path": "conditions.temperature.setpoint_kelvin",
                    "value": {"literal": "hot"},
                }
            },
            "compared against 'hot', which is not a number",
        ),
        (
            {
                "where": {
                    "op": "contains",
                    "path": "conditions.temperature.setpoint_kelvin",
                    "value": {"literal": "3"},
                }
            },
            "needs a text column",
        ),
        (
            {"where": {"op": "gt", "path": "reaction_id", "value": {"literal": 1}}},
            "needs a numeric or temporal column",
        ),
        (
            {
                "aggregate": {
                    "group_by": ["inputs.components.smiles"],
                    "measures": [{"fn": "count", "name": "n"}],
                }
            },
            "needs a scalar column",
        ),
        (
            {
                "aggregate": {"measures": [{"fn": "count", "name": "n"}]},
                "order_by": [{"key": "nope"}],
            },
            "measure name or a group_by path",
        ),
    ],
)
def test_refused(payload, match):
    with pytest.raises(query.QueryError, match=match):
        _compile(payload)


@pytest.mark.parametrize(
    "payload",
    [
        # A measure name reaches the SQL as text, so it is held to an identifier shape.
        {"aggregate": {"measures": [{"fn": "count", "name": "n; DROP TABLE x"}]}},
        # No literal, or a compound beside one.
        {"where": {"op": "eq", "path": "reaction_id", "value": {}}},
        {"where": {"op": "eq", "path": "reaction_id", "value": {"literal": None}}},
        {
            "where": {
                "op": "eq",
                "path": "reaction_id",
                "value": {"literal": "a", "compound": "b"},
            }
        },
        {"limit": 0},
        {"aggregate": {"measures": [{"fn": "sum", "name": "n"}]}},
        {"where": {"op": "and", "clauses": []}},
    ],
)
def test_rejected_before_compilation(payload):
    with pytest.raises(ValidationError):
        query.Query.model_validate(payload)


@pytest.mark.parametrize(
    "payload",
    [
        # A misspelled top-level key: dropped, this is Query() and matches everything.
        {"structure": {"path": "inputs.components.smiles", "smarts": "c1ccccc1"}},
        {"wehre": {"op": "is_null", "path": "reaction_id"}},
        # Misspelled inside a predicate, where the surviving model is still valid: the
        # quantifier keeps its body but loses the pattern, and the substructure node
        # then has neither smarts nor compound.
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {"op": "substructure", "path": "smiles", "smart": "c1ccccc1"},
            }
        },
        {"where": {"op": "eq", "path": "reaction_id", "value": {"literl": "a"}}},
        {"limit": 10, "ordr_by": []},
    ],
)
def test_an_unknown_key_is_refused_rather_than_dropped(payload):
    # Dropping one does not fail here, it widens: every narrowing field is optional or
    # sits under a discriminated union, so the survivor is a valid query missing the
    # clause the caller wrote -- and a Query with no ``where`` is every reaction in the
    # corpus, returned without a warning.
    with pytest.raises(ValidationError, match=r"[Ee]xtra"):
        query.Query.model_validate(payload)


def test_a_query_with_no_where_matches_everything():
    # What the payloads above validate to once their unknown key is dropped, and why
    # refusing them is more than typo-catching: no predicate compiles to no WHERE.
    assert "WHERE" not in query.compile_query(query.Query()).sql


# Reductions over a repeated level


def test_ordering_by_a_reduction_over_a_repeated_path():
    # A yield lives under outcomes, products, and measurements, so ordering by it needs
    # the list reduced to the one number the reaction is judged by.
    compiled = _compile(
        {
            "order_by": [
                {
                    "key": {
                        "reduce": "max",
                        "path": "outcomes.products.measurements.percentage.value",
                    },
                    "descending": True,
                }
            ],
            "limit": 10,
        }
    )
    assert "list_max(" in compiled.sql
    assert compiled.sql.endswith("DESC LIMIT 10")


def test_max_rows_bounds_a_query_that_asked_for_no_limit():
    # The grammar leaves limit optional, so the unbounded query is the ordinary one: a
    # predicate matching much of the corpus returns all of it to whoever ran it.
    compiled = _compile({}, max_rows=100)
    assert compiled.sql.endswith(" LIMIT 100")
    assert compiled.limit == 100


def test_max_rows_clamps_a_query_asking_for_more():
    # A bound an explicit limit can exceed bounds nothing.
    compiled = _compile({"limit": 5000}, max_rows=100)
    assert compiled.sql.endswith(" LIMIT 100")
    assert compiled.limit == 100


def test_max_rows_leaves_a_smaller_limit_alone():
    compiled = _compile({"limit": 10}, max_rows=100)
    assert compiled.sql.endswith(" LIMIT 10")
    assert compiled.limit == 10


def test_a_limit_of_zero_is_not_read_as_no_limit():
    # The trap in `query.limit or max_rows`: a falsy limit reads as absent, so a query
    # asking for no rows would be served max_rows of them. Held off by the model's
    # gt=0 today, which is not where the compiler should rest.
    compiled = query.compile_query(query.Query.model_construct(limit=0), max_rows=100)
    assert compiled.limit == 0


def test_a_max_rows_no_query_can_satisfy_is_refused():
    # Zero compiles to a LIMIT nothing satisfies and a negative one to SQL DuckDB
    # refuses at execution, both far from whoever passed it.
    for value in (0, -5):
        with pytest.raises(ValueError, match="which no query can return"):
            _compile({}, max_rows=value)


def test_without_max_rows_a_query_is_as_stated():
    assert _compile({}).limit is None
    assert " LIMIT " not in _compile({}).sql
    assert _compile({"limit": 5000}).limit == 5000


def test_a_reduction_reaches_the_same_rows_the_elements_do():
    # The reduction is over the reaction's own elements, so it agrees with the list the
    # projection holds rather than with a corpus-wide aggregate.
    compiled = _compile(
        {
            "order_by": [
                {
                    "key": {
                        "reduce": "max",
                        "path": "outcomes.products.measurements.percentage.value",
                    }
                }
            ]
        }
    )
    resolved = query.resolve("outcomes.products.measurements.percentage.value")
    assert resolved.expression in compiled.sql


def test_a_measure_may_reduce_a_repeated_path():
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["conditions.temperature.setpoint_kelvin"],
                "measures": [
                    {
                        "fn": "avg",
                        "path": {
                            "reduce": "max",
                            "path": "outcomes.products.measurements.percentage.value",
                        },
                        "name": "best_yield",
                    }
                ],
            }
        }
    )
    assert "avg(list_max(" in compiled.sql


@pytest.mark.parametrize(
    ("reducer", "expected"),
    [
        ("min", "list_min("),
        ("max", "list_max("),
        ("avg", "list_avg("),
        ("sum", "list_sum("),
        # Counting what is there means filtering the nulls a list may hold, since len()
        # would count them.
        ("count", "len(list_filter("),
    ],
)
def test_each_reducer_compiles_to_its_list_aggregate(reducer, expected):
    compiled = _compile(
        {
            "order_by": [
                {
                    "key": {
                        "reduce": reducer,
                        "path": "outcomes.products.measurements.percentage.value",
                    }
                }
            ]
        }
    )
    assert expected in compiled.sql


def test_a_reduction_over_a_scalar_path_is_refused():
    # A scalar needs no reducing, and accepting one would give the same query two
    # spellings, one of which wraps a value in a single-element list.
    with pytest.raises(query.QueryError, match="already scalar"):
        _compile(
            {
                "order_by": [
                    {
                        "key": {
                            "reduce": "max",
                            "path": "conditions.temperature.setpoint_kelvin",
                        }
                    }
                ]
            }
        )


@pytest.mark.parametrize(
    ("reducer", "message"),
    [
        ("min", "needs a numeric or temporal column, not string"),
        ("max", "needs a numeric or temporal column, not string"),
        ("avg", "needs a numeric column, not string"),
        ("sum", "needs a numeric column, not string"),
    ],
)
def test_an_arithmetic_reduction_over_text_is_refused(reducer, message):
    # Summing a list of strings is a DuckDB error rather than an answer, and a query
    # that cannot mean anything is worth refusing where it is compiled.
    with pytest.raises(query.QueryError, match=message):
        _compile(
            {
                "order_by": [
                    {
                        "key": {
                            "reduce": reducer,
                            "path": "outcomes.products.identifiers.value",
                        }
                    }
                ]
            }
        )


def test_counting_a_repeated_text_path_is_allowed():
    # How many identifiers a reaction's products carry is a number, whatever the
    # identifiers themselves hold.
    compiled = _compile(
        {
            "order_by": [
                {
                    "key": {
                        "reduce": "count",
                        "path": "outcomes.products.identifiers.value",
                    }
                }
            ]
        }
    )
    assert "len(list_filter(" in compiled.sql


def test_an_arithmetic_measure_over_text_is_refused():
    # The same rule reaches a measure that names a scalar column directly.
    with pytest.raises(query.QueryError, match="needs a numeric column"):
        _compile(
            {
                "aggregate": {
                    "measures": [
                        {"fn": "avg", "path": "reaction_id", "name": "mean_id"}
                    ]
                }
            }
        )


def _measured_type(measure) -> pa.DataType:
    """Returns the Arrow type a measure's column comes back as, planned on no rows."""
    compiled = _compile({"aggregate": {"measures": [{**measure, "name": "measured"}]}})
    connection = duckdb.connect()
    connection.register(query.TABLE, query.SCHEMA.empty_table())
    try:
        table = connection.sql(compiled.sql, params=compiled.literals).to_arrow_table()
    finally:
        connection.close()
    return table.schema.field("measured").type


_ADDITION_ORDER = "inputs.addition_order"


@pytest.mark.parametrize(
    "measure",
    [
        {"fn": "sum", "path": "conditions.stirring.rate.rpm"},
        {"fn": "sum", "path": {"reduce": "count", "path": "inputs.components"}},
        {"fn": "sum", "path": {"reduce": "sum", "path": _ADDITION_ORDER}},
        {"fn": "sum", "path": {"reduce": "max", "path": _ADDITION_ORDER}},
        # A summed reduction is an integer under whichever measure reads it, not only
        # under a sum, which would cast it again.
        {"fn": "min", "path": {"reduce": "sum", "path": _ADDITION_ORDER}},
        {"fn": "max", "path": {"reduce": "sum", "path": _ADDITION_ORDER}},
    ],
)
def test_a_sum_of_integers_comes_back_as_an_integer(measure):
    # DuckDB sums integers as HUGEINT, which Arrow carries as decimal128(38, 0) and
    # Python reads as a Decimal: a sum of counts would arrive as a different kind of
    # number from the counts, and as a string once json.dumps(default=str) saw it.
    assert _measured_type(measure) == pa.int64()


@pytest.mark.parametrize(
    "measure",
    [
        {"fn": "sum", "path": "conditions.temperature.setpoint_kelvin"},
        {
            "fn": "sum",
            "path": {
                "reduce": "sum",
                "path": "outcomes.products.measurements.percentage.value",
            },
        },
        {"fn": "sum", "path": {"reduce": "avg", "path": _ADDITION_ORDER}},
    ],
)
def test_a_sum_of_floating_point_values_stays_a_double(measure):
    assert _measured_type(measure) == pa.float64()


_CREATED = "provenance.record_created.time.timestamp"
_MODIFIED = "provenance.record_modified.time.timestamp"


@pytest.mark.parametrize(
    "measure",
    [
        {"fn": "min", "path": _CREATED},
        {"fn": "max", "path": _CREATED},
        {"fn": "min", "path": {"reduce": "min", "path": _MODIFIED}},
        {"fn": "max", "path": {"reduce": "max", "path": _MODIFIED}},
        {"fn": "max", "path": {"reduce": "min", "path": _MODIFIED}},
    ],
)
def test_the_least_or_greatest_timestamp_comes_back_as_a_date(measure):
    assert _measured_type(measure) == pa.date32()


@pytest.mark.parametrize("fn", ["sum", "avg"])
@pytest.mark.parametrize(
    "path", [_CREATED, {"reduce": "min", "path": _MODIFIED}], ids=["scalar", "reduced"]
)
def test_adding_days_in_a_measure_is_refused(fn, path):
    # min and max only compare their values, which days support; sum and avg are
    # arithmetic, which the grammar keeps to numbers.
    with pytest.raises(query.QueryError, match="needs a numeric column, not date32"):
        _compile(
            {"aggregate": {"measures": [{"fn": fn, "path": path, "name": "measured"}]}}
        )


@pytest.mark.parametrize("reducer", ["sum", "avg"])
def test_adding_days_in_a_reduction_is_refused(reducer):
    with pytest.raises(
        query.QueryError, match=f"{_MODIFIED}: {reducer} needs a numeric column"
    ):
        _compile({"order_by": [{"key": {"reduce": reducer, "path": _MODIFIED}}]})


@pytest.mark.parametrize("reducer", ["min", "max"])
def test_ordering_by_a_reduced_timestamp_runs(reducer):
    compiled = _compile(
        {
            "order_by": [
                {"key": {"reduce": reducer, "path": _MODIFIED}, "descending": True}
            ]
        }
    )
    assert f"ORDER BY list_{reducer}(" in compiled.sql
    assert _run(compiled) == []


@pytest.mark.parametrize("reducer", ["min", "max"])
def test_a_reduced_timestamp_reads_the_pivot_where_one_covers_its_level(reducer):
    sql = _pivot_sql(
        {"order_by": [{"key": {"reduce": reducer, "path": _MODIFIED}}]},
        pivot=_every_level,
    )
    assert f"list_{reducer}(" not in sql
    assert f"(SELECT {reducer}(CAST(r0.element.time.timestamp AS DATE)) " in sql
    assert (
        "FROM pivot_provenance_record_modified AS r0 "
        "WHERE r0.reaction_id = reactions.reaction_id)"
    ) in sql


def test_datasets_rank_by_their_earliest_modification():
    # When a dataset was submitted is the first modification any of its reactions
    # records, and the newest submission is the dataset where that is latest.
    compiled = _compile(
        {
            "aggregate": {
                "group_by": ["dataset_id"],
                "measures": [
                    {
                        "fn": "min",
                        "path": {"reduce": "min", "path": _MODIFIED},
                        "name": "submitted",
                    }
                ],
            },
            "order_by": [{"key": "submitted", "descending": True}],
            "limit": 1,
        }
    )
    assert "min(list_min(" in compiled.sql
    assert compiled.sql.endswith('ORDER BY "submitted" DESC LIMIT 1')
    assert _run(compiled) == []


def test_ordering_by_a_summed_reduction_orders_by_an_integer():
    compiled = _compile(
        {"order_by": [{"key": {"reduce": "sum", "path": _ADDITION_ORDER}}]}
    )
    assert "ORDER BY CAST(list_sum(" in compiled.sql
    assert _run(compiled) == []


def test_an_aggregated_query_cannot_order_by_a_reduction():
    # After grouping there is no reaction left to reduce over; the reduction belongs
    # inside a measure, where it is one input to the aggregate.
    with pytest.raises(query.QueryError, match="reduce inside a measure"):
        _compile(
            {
                "aggregate": {"measures": [{"fn": "count", "name": "n"}]},
                "order_by": [
                    {
                        "key": {
                            "reduce": "max",
                            "path": "outcomes.products.measurements.percentage.value",
                        }
                    }
                ],
            }
        )


def test_a_reduction_runs():
    # The expression has to be DuckDB the planner accepts, not merely a string.
    compiled = _compile(
        {
            "order_by": [
                {
                    "key": {
                        "reduce": "max",
                        "path": "outcomes.products.measurements.percentage.value",
                    },
                    "descending": True,
                }
            ],
            "limit": 5,
        }
    )
    assert _run(compiled) == []


# The whole point


def test_no_expressible_query_needs_a_join_or_recursion():
    # The cost bound is structural: the grammar has one relation and no way to name
    # another, no recursion, and no set-returning function. This asserts the surface
    # rather than any one query -- a node type that broke it would fail here.
    fields = set(query.Query.model_fields)
    assert fields == {"where", "aggregate", "order_by", "limit"}
    operators = set()
    for member in (
        query.And,
        query.Or,
        query.Not,
        query.Quantifier,
        query.Comparison,
        query.NullCheck,
    ):
        operators.update(typing.get_args(member.model_fields["op"].annotation))
    assert operators == {
        "and",
        "or",
        "not",
        "exists",
        "forall",
        "eq",
        "ne",
        "lt",
        "le",
        "gt",
        "ge",
        "contains",
        "starts_with",
        "ends_with",
        "is_null",
        "not_null",
    }


@pytest.mark.parametrize(
    "table",
    [
        # The cost bound is the point of the grammar, so the one string a caller can
        # put into the FROM clause must not be able to add a relation to it.
        "reactions, range(1000000000)",
        "reactions AS a, reactions AS b",
        "read_parquet('/etc/hosts')",
    ],
)
def test_a_table_that_is_not_an_identifier_is_refused(table):
    with pytest.raises(query.QueryError, match="not an identifier"):
        query.compile_query(query.Query(), table=table)


def test_a_plain_relation_name_is_still_allowed():
    assert query.compile_query(query.Query(), table="projections").sql.endswith(
        "FROM projections"
    )


def test_an_internal_column_is_refused():
    # structure_id is real in the schema but internal to the artifacts: its values are
    # not stable across builds, so a comparison against one is refused at resolution.
    with pytest.raises(query.QueryError, match="internal"):
        query.resolve("inputs.components.structure_id")


@pytest.mark.parametrize(
    "path",
    [
        "provenance.record_created.time.value",
        "provenance.experiment_start.value",
    ],
)
def test_a_recorded_date_is_answered_by_its_timestamp_not_its_spelling(path):
    # The string a depositor wrote is kept, because the timestamp is an interpretation
    # and is null for the dates no evidence settles. It is not what a date question is
    # asked against: the corpus spells dates ten ways, so matching text finds a fraction
    # of what it asks for and reads as if it found all of it.
    with pytest.raises(query.QueryError, match="internal"):
        query.resolve(path)
    assert query.resolve(path.replace(".value", ".timestamp")).type == pa.date32()


@pytest.mark.parametrize(
    ("path", "literal", "expected"),
    [
        ("conditions.temperature.setpoint_kelvin", "300", 300),
        ("conditions.temperature.setpoint_kelvin", "298.15", 298.15),
        ("conditions.temperature.setpoint_kelvin", "-1.5e2", -150.0),
        ("conditions.stirring.rate.rpm", "600", 600),
        ("conditions.reflux", "true", True),
        ("conditions.reflux", "false", False),
    ],
)
def test_a_quoted_literal_binds_as_what_its_column_holds(path, literal, expected):
    # A model quotes a number or a boolean it means, and the column's type says which,
    # as a date column's says a string is a day.
    compiled = _compile(
        {"where": {"op": "eq", "path": path, "value": {"literal": literal}}}
    )
    assert compiled.literals == {"literal_0": expected}
    assert type(compiled.literals["literal_0"]) is type(expected)
    assert _run(compiled) == []


def test_a_quoted_number_compared_against_text_stays_text():
    compiled = _compile(
        {"where": {"op": "eq", "path": "reaction_id", "value": {"literal": "241"}}}
    )
    assert compiled.literals == {"literal_0": "241"}


@pytest.mark.parametrize(
    ("path", "literal", "what"),
    [
        # JSON's spelling of a number and nothing looser: no special values, no
        # surrounding whitespace, no digit separators, nothing too large to represent.
        ("conditions.temperature.setpoint_kelvin", "NaN", "not a number"),
        ("conditions.temperature.setpoint_kelvin", "Infinity", "not a number"),
        ("conditions.temperature.setpoint_kelvin", " 300", "not a number"),
        ("conditions.temperature.setpoint_kelvin", "1_000", "not a number"),
        ("conditions.temperature.setpoint_kelvin", "1e400", "not a number"),
        pytest.param(
            "conditions.temperature.setpoint_kelvin",
            "1" * 5000,
            "not a number",
            id="more-digits-than-int-reads",
        ),
        ("conditions.reflux", "True", "neither true nor false"),
        ("conditions.reflux", "1", "neither true nor false"),
    ],
)
def test_a_quoted_literal_its_column_cannot_read_is_refused(path, literal, what):
    payload = {"where": {"op": "eq", "path": path, "value": {"literal": literal}}}
    with pytest.raises(
        query.QueryError,
        match=re.escape(f"compared against {literal!r}, which is {what}"),
    ):
        _compile(payload)


_WHEN = "provenance.record_created.time.timestamp"
_DAY_OF = f"CAST({_WHEN} AS DATE)"


@pytest.mark.parametrize(
    ("op", "literal", "expected"),
    [
        ("ge", "2025-01-01", datetime.date(2025, 1, 1)),
        ("lt", "2026-01-01", datetime.date(2026, 1, 1)),
        ("eq", "2025-01-01", datetime.date(2025, 1, 1)),
    ],
)
def test_a_timestamp_compares_by_day_against_a_date_literal(op, literal, expected):
    # Both sides are days: the column is cast to its date and the literal binds as one,
    # so asking for a day matches every time on it.
    compiled = _compile(
        {"where": {"op": op, "path": _WHEN, "value": {"literal": literal}}}
    )
    assert compiled.literals == {"literal_0": expected}
    assert f"{_DAY_OF} {query._COMPARISONS[op]} $literal_0" in compiled.sql
    assert _run(compiled) == []


def test_a_null_check_on_a_timestamp_runs():
    compiled = _compile({"where": {"op": "is_null", "path": _WHEN}})
    assert f"{_DAY_OF} IS NULL" in compiled.sql
    assert _run(compiled) == []


def test_a_date_column_compares_as_a_date_not_as_text():
    # A string beside a DATE compares as text in DuckDB and answers by spelling, so the
    # literal binds as a date.
    compiled = query.compile_query(
        query.Query.model_validate(
            {"where": {"op": "ge", "path": "day", "value": {"literal": "2025-01-01"}}}
        ),
        schema=_DATES,
    )
    assert compiled.literals == {"literal_0": datetime.date(2025, 1, 1)}
    connection = duckdb.connect()
    connection.register(
        query.TABLE,
        pa.table(
            {
                "reaction_id": ["ord-1", "ord-2"],
                "day": [datetime.date(2024, 12, 31), datetime.date(2025, 2, 1)],
            },
            schema=_DATES,
        ),
    )
    try:
        assert connection.execute(compiled.sql, compiled.literals).fetchall() == [
            ("ord-2",)
        ]
    finally:
        connection.close()


@pytest.mark.parametrize(
    "literal",
    [
        "2025-01-01T12:30:00",
        "2025-01-01 12:30:00",
        "2025-01-01T00:00:00",
        "2025-01-01T12:30:00.250000",
        "2025-01-01T12:30:00+05:00",
        "2025-01-01T12:30:00Z",
    ],
)
@pytest.mark.parametrize(
    ("path", "schema"),
    [(_WHEN, query.SCHEMA), ("day", _DATES)],
    ids=["timestamp", "date"],
)
def test_a_literal_carrying_a_time_is_refused(literal, path, schema):
    # Read as its day, a time would answer for every reaction on that day while reading
    # as an answer about the moment it names; midnight is refused as well, since the
    # literal still says more than the column can compare.
    with pytest.raises(
        query.QueryError,
        match=rf"{path}: timestamps compare by day, .* carries a time; write the date",
    ):
        query.compile_query(
            query.Query.model_validate(
                {"where": {"op": "ge", "path": path, "value": {"literal": literal}}}
            ),
            schema=schema,
        )


@pytest.mark.parametrize(
    "literal",
    [
        "last tuesday",
        "2025-13-45",
        "",
        "20250101",
        "2025-W01-3",
        "2025-001",
        "2025-1-1",
    ],
)
def test_a_literal_that_is_not_a_date_is_refused_where_it_compiles(literal):
    # Python reads the compact and week spellings as ISO dates too; only YYYY-MM-DD is
    # accepted, the one spelling the prompt teaches.
    with pytest.raises(query.QueryError, match="not an ISO 8601 date, YYYY-MM-DD"):
        _compile({"where": {"op": "ge", "path": _WHEN, "value": {"literal": literal}}})


@pytest.mark.parametrize("pivoted", [False, True], ids=["lists", "pivot"])
def test_a_timestamp_inside_a_quantifier_compares_by_day(pivoted):
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "provenance.record_modified",
                "where": {
                    "op": "eq",
                    "path": "time.timestamp",
                    "value": {"literal": "2023-01-15"},
                },
            }
        },
        pivot=_every_level if pivoted else None,
    )
    variable = "x0.element" if pivoted else "e0"
    assert f"CAST({variable}.time.timestamp AS DATE) = $literal_0" in compiled.sql
    assert compiled.literals == {"literal_0": datetime.date(2023, 1, 15)}


def test_grouping_by_a_timestamp_groups_by_day():
    compiled = _compile(
        {
            "aggregate": {
                "group_by": [_WHEN],
                "measures": [{"fn": "count", "name": "reactions"}],
            }
        }
    )
    assert f'SELECT {_DAY_OF} AS "{_WHEN}"' in compiled.sql
    connection = duckdb.connect()
    connection.register(query.TABLE, query.SCHEMA.empty_table())
    try:
        table = connection.sql(compiled.sql).to_arrow_table()
    finally:
        connection.close()
    assert table.schema.field(_WHEN).type == pa.date32()


@pytest.mark.parametrize("grouped", [False, True])
def test_ordering_by_a_timestamp_orders_by_day(grouped):
    body: dict = {"order_by": [{"key": _WHEN, "descending": True}]}
    if grouped:
        body["aggregate"] = {
            "group_by": [_WHEN],
            "measures": [{"fn": "count", "name": "reactions"}],
        }
    compiled = _compile(body)
    assert compiled.sql.endswith(f"ORDER BY {_DAY_OF} DESC")
    assert _run(compiled) == []


def test_counting_distinct_timestamps_counts_days():
    compiled = _compile(
        {
            "aggregate": {
                "measures": [{"fn": "count_distinct", "path": _WHEN, "name": "days"}]
            }
        }
    )
    assert f"count(DISTINCT {_DAY_OF})" in compiled.sql


def test_a_reduced_timestamp_reads_each_element_as_its_day():
    compiled = _compile({"order_by": [{"key": {"reduce": "max", "path": _MODIFIED}}]})
    assert "ORDER BY list_max(CAST(list_transform(" in compiled.sql
    assert compiled.sql.endswith("lambda x: x.timestamp) AS DATE[]))")
    assert _run(compiled) == []


_EDITED_FOR_A_FIX = {
    "reduce": "max",
    "path": _MODIFIED,
    "where": {"op": "contains", "path": "details", "value": {"literal": "fix"}},
}


def test_a_filtered_reduction_over_the_lists_reads_each_timestamp_as_its_day():
    compiled = _compile({"order_by": [{"key": _EDITED_FOR_A_FIX}]})
    assert "lambda x: CAST(x.time.timestamp AS DATE)))" in compiled.sql
    assert _run(compiled) == []


def test_a_filtered_reduction_over_a_pivot_reads_each_timestamp_as_its_day():
    sql = _pivot_sql({"order_by": [{"key": _EDITED_FOR_A_FIX}]}, pivot=_every_level)
    assert "(SELECT max(CAST(r0.element.time.timestamp AS DATE)) " in sql


def test_an_ordered_comparison_still_refuses_text():
    with pytest.raises(query.QueryError, match="numeric or temporal"):
        _compile(
            {"where": {"op": "gt", "path": "reaction_id", "value": {"literal": "a"}}}
        )


def test_suggestions_do_not_name_internal_columns():
    # A near-miss like 'structure' is exactly what a model gropes for when asked a
    # structure question; the suggestion must not teach it the withheld name.
    with pytest.raises(query.QueryError, match="no field named") as excinfo:
        query.resolve("inputs.components.structure")
    assert "structure_id" not in str(excinfo.value)


# Structure predicates


def _substructure(smarts="c1ccncc1", path="smiles"):
    return {"op": "substructure", "path": path, "smarts": smarts}


def test_substructure_compiles_to_a_bitmap_test():
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": _substructure(),
                }
            }
        )
    )
    assert "get_bit(CAST($structure_0 AS BITSTRING)" in compiled.sql
    assert "e0.structure_id IS NOT NULL" in compiled.sql
    assert f"+ {query.STRUCTURE_OFFSET})::INTEGER" in compiled.sql
    (parameter,) = compiled.structures
    assert parameter.op == "substructure"
    assert parameter.pattern == "c1ccncc1"
    assert parameter.compound is None


def test_equal_structure_predicates_share_one_parameter():
    # The executor screens and verifies each distinct predicate once, however many
    # times the query states it.
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "or",
                    "clauses": [
                        {
                            "op": "exists",
                            "path": "inputs.components",
                            "where": _substructure(),
                        },
                        {
                            "op": "exists",
                            "path": "outcomes.products",
                            "where": _substructure(),
                        },
                    ],
                }
            }
        )
    )
    assert len(compiled.structures) == 1
    assert compiled.sql.count("$structure_0") == 2


def test_a_substructure_respects_stereocenters_unless_told_not_to():
    assert query.Substructure.model_validate(_substructure()).chirality is True
    told = query.Substructure.model_validate(_substructure() | {"chirality": False})
    assert told.chirality is False


def test_predicates_differing_only_in_chirality_are_two_parameters():
    # Their match sets differ, so sharing one parameter would answer one of them with
    # the other's bitmap.
    pattern = "C[C@@H](N)C(=O)O"
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "and",
                    "clauses": [
                        {
                            "op": "exists",
                            "path": "inputs.components",
                            "where": _substructure(pattern),
                        },
                        {
                            "op": "exists",
                            "path": "inputs.components",
                            "where": _substructure(pattern) | {"chirality": False},
                        },
                    ],
                }
            }
        )
    )
    assert [parameter.chirality for parameter in compiled.structures] == [True, False]


def _reaction_smarts(smarts, **fields):
    return {"where": {"op": "reaction_smarts", "smarts": smarts} | fields}


def test_a_reaction_smarts_needs_a_template():
    with pytest.raises(ValidationError, match="no templates"):
        query.Query.model_validate(_reaction_smarts(">>"))


def test_a_reaction_smarts_that_does_not_parse_is_refused():
    with pytest.raises(ValidationError, match="does not parse"):
        query.Query.model_validate(_reaction_smarts("C(=O>>C"))


def test_a_reaction_smarts_compiles_to_one_structure_predicate_per_template():
    # Reactant templates bind REACTANT components and product templates products, each
    # in its own quantifier: every template has to match, unlike the cartridge's @>,
    # which accepts any one per side.
    compiled = _compile(_reaction_smarts("C(=O)O.N>>C(=O)N"))
    assert [parameter.pattern for parameter in compiled.structures] == [
        "C(=O)O",
        "N",
        "C(=O)N",
    ]
    assert compiled.sql.count("> 0, false)") == 3


def test_two_templates_on_a_side_need_two_molecules():
    # One count over the reactants, of components matching either template; the
    # single product template needs none.
    compiled = _compile(_reaction_smarts("C(=O)O.N>>C(=O)N"))
    assert compiled.sql.count(">= 2)") == 1
    assert compiled.sql.count("list_distinct(") == 1
    assert list(compiled.literals.values()) == ["REACTANT"] * 3


def test_only_a_count_reduces_distinct_values():
    reduction = query.Reduction(
        reduce="min", path="outcomes.products.measurements.percentage.value"
    )
    with pytest.raises(ValueError, match="distinct applies to count"):
        query._reduced(reduction, projection.SCHEMA, distinct=True)


def test_every_subset_of_templates_is_counted():
    # Three reactant templates: three pairs and the triple. Two product templates: one.
    compiled = _compile(_reaction_smarts("C.N.O>>C.N"))
    assert compiled.sql.count(">= 2)") == 4
    assert compiled.sql.count(">= 3)") == 1


def test_a_grouped_template_is_one_molecule():
    compiled = _compile(_reaction_smarts("(C(=O)O.N)>>C(=O)N"))
    assert [parameter.pattern for parameter in compiled.structures] == [
        "C(=O)O.N",
        "C(=O)N",
    ]
    assert ">= " not in compiled.sql


def test_a_reaction_smarts_holds_at_most_five_templates_per_side():
    _compile(_reaction_smarts("C.C.C.C.C>>C"))
    with pytest.raises(ValidationError, match="at most 5"):
        query.Query.model_validate(_reaction_smarts("C.C.C.C.C.C>>C"))


def test_an_agent_template_binds_a_component_that_is_not_a_reactant():
    compiled = _compile(_reaction_smarts(">[Pd]>"))
    assert [parameter.pattern for parameter in compiled.structures] == ["[#46]"]
    assert "reaction_role <> $literal_0" in compiled.sql
    assert list(compiled.literals.values()) == ["REACTANT"]


def test_a_reaction_smarts_ignores_atom_maps():
    mapped = _compile(_reaction_smarts("[C:1](=O)O.[N:2]>>[C:1](=O)[N:2]"))
    plain = _compile(_reaction_smarts("C(=O)O.N>>C(=O)N"))
    assert mapped.sql == plain.sql
    assert mapped.structures == plain.structures


def test_a_reaction_smarts_passes_chirality_to_every_template():
    respected = _compile(_reaction_smarts("C(=O)O.N>>C(=O)N"))
    assert {parameter.chirality for parameter in respected.structures} == {True}
    ignored = _compile(_reaction_smarts("C(=O)O.N>>C(=O)N", chirality=False))
    assert {parameter.chirality for parameter in ignored.structures} == {False}


def test_a_reaction_smarts_keeps_cxsmiles_stereo_groups_and_refuses_bad_extensions():
    compiled = _compile(_reaction_smarts("CC>>C[C@H](N)O |&1:3|"))
    assert [parameter.pattern for parameter in compiled.structures] == [
        "CC",
        "C[C@&H1](N)O |&1:1|",
    ]
    with pytest.raises(ValidationError, match="reaction SMARTS does not parse"):
        query.Query.model_validate(_reaction_smarts("C>>C |bogus|"))


def test_a_reaction_smarts_is_a_condition_on_the_reaction():
    with pytest.raises(query.QueryError, match="whole reaction"):
        _compile(
            {
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": {"op": "reaction_smarts", "smarts": "C>>C"},
                }
            }
        )


def test_similarity_compiles_with_its_threshold():
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": {
                        "op": "similarity",
                        "path": "smiles",
                        "smiles": "CCO",
                        "threshold": 0.7,
                    },
                }
            }
        )
    )
    (parameter,) = compiled.structures
    assert parameter.op == "similarity"
    assert parameter.pattern == "CCO"
    assert parameter.threshold == 0.7


def test_a_smarts_with_an_explicit_hydrogen_is_merged_with_a_warning():
    # Measured: [H]OC fails the fingerprint screen against methanol even though the
    # merged query matches it, so the hydrogens are folded into heavy-atom H counts
    # rather than silently missing true hits.
    with pytest.warns(UserWarning, match="rewritten"):
        model = query.Substructure.model_validate(
            {"op": "substructure", "path": "smiles", "smarts": "[H]OC"}
        )
    merged = Chem.MolFromSmarts(model.smarts)
    assert merged is not None
    assert not any(atom.GetAtomicNum() == 1 for atom in merged.GetAtoms())
    assert Chem.MolFromSmiles("CO").HasSubstructMatch(merged)


@pytest.mark.parametrize("smarts", ["[H][H]", "[2H]OC", "[2H]"])
def test_an_unfoldable_explicit_hydrogen_passes_through(smarts):
    # These hydrogens cannot be implicit in a stored molecule either -- an isotope and
    # H2 have no heavy atom to hide in -- so they are real graph atoms the query
    # already matches. Many ORD reactions have an [H][H] component, so rewriting or
    # refusing them would lose exactly the queries that work.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        model = query.Substructure.model_validate(
            {"op": "substructure", "path": "smiles", "smarts": smarts}
        )
    assert model.smarts == smarts


@pytest.mark.parametrize("smarts", ["", "[]"])
def test_a_smarts_with_no_atoms_is_refused(smarts):
    # An empty query fingerprints to no bits, so the screen admits the whole corpus
    # and verification then rejects all of it: an empty answer at full cost.
    with pytest.raises(ValueError, match=r"no atoms|does not parse"):
        query.Substructure.model_validate(
            {"op": "substructure", "path": "smiles", "smarts": smarts}
        )


def test_a_similarity_smiles_with_no_atoms_is_refused():
    with pytest.raises(ValueError, match="no atoms"):
        query.Similarity.model_validate(
            {"op": "similarity", "path": "smiles", "smiles": "", "threshold": 0.5}
        )


def test_an_h_count_smarts_is_accepted():
    query.Substructure.model_validate(
        {"op": "substructure", "path": "smiles", "smarts": "[OX2H]C"}
    )


def test_an_unparseable_smarts_is_refused():
    with pytest.raises(ValueError, match="does not parse"):
        query.Substructure.model_validate(
            {"op": "substructure", "path": "smiles", "smarts": "not-smarts"}
        )


def test_a_substructure_on_a_non_smiles_column_is_refused():
    with pytest.raises(query.QueryError, match="smiles"):
        query.compile_query(
            query.Query.model_validate(
                {
                    "where": {
                        "op": "exists",
                        "path": "inputs.components",
                        "where": _substructure(path="reaction_role"),
                    }
                }
            )
        )


def test_a_substructure_on_the_reaction_smiles_is_refused():
    # The reaction-level smiles is a reaction, not a molecule; it has no structure ID
    # and reaction substructure search is a different operation.
    with pytest.raises(query.QueryError, match="no structure ID"):
        query.compile_query(
            query.Query.model_validate({"where": _substructure(path="smiles")})
        )


def test_an_unquantified_substructure_is_refused():
    with pytest.raises(query.QueryError, match="exists or forall"):
        query.compile_query(
            query.Query.model_validate(
                {"where": _substructure(path="inputs.components.smiles")}
            )
        )


def test_a_similarity_threshold_is_required_and_bounded():
    with pytest.raises(ValueError, match="threshold"):
        query.Similarity.model_validate(
            {"op": "similarity", "path": "smiles", "smiles": "CCO"}
        )
    with pytest.raises(ValueError, match="less than or equal to 1"):
        query.Similarity.model_validate(
            {"op": "similarity", "path": "smiles", "smiles": "CCO", "threshold": 1.5}
        )


# Every predicate that takes a compound name, complete but for the name.
_NAMED = {
    "substructure": {"op": "substructure", "path": "smiles"},
    "similarity": {"op": "similarity", "path": "smiles", "threshold": 0.7},
    "same_compound": {"op": "same_compound", "path": "smiles"},
    "same_parent": {"op": "same_parent", "path": "smiles"},
}


def _named(op, name):
    return {
        "where": {
            "op": "exists",
            "path": "inputs.components",
            "where": _NAMED[op] | {"compound": name},
        }
    }


@pytest.mark.parametrize("op", sorted(_NAMED))
@pytest.mark.parametrize(
    "name",
    [
        "2-pyridone",
        "N,N-dimethylformamide",
        "tert-butanol",
        "acetic acid",
        "(S)-2-methylbutan-1-ol",
        "α-pinene",
        pytest.param("x" * 500, id="500 characters"),
    ],
)
def test_a_compound_name_is_any_name_a_resolver_takes(op, name):
    # The name goes to the resolver and nowhere else -- the SQL tests the bitmap its
    # match set becomes -- so it need not be shaped like an identifier.
    compiled = _compile(_named(op, name))
    assert [(p.op, p.compound) for p in compiled.structures] == [(op, name)]
    assert name not in compiled.sql


@pytest.mark.parametrize("op", sorted(_NAMED))
@pytest.mark.parametrize(
    ("name", "match"),
    [
        ("", "at least 1 character"),
        ("   ", "blank"),
        (" pyridine", "surrounding whitespace"),
        ("pyridine\n", "surrounding whitespace"),
        # A line break inside a name splits the resolver's log line in two, and a
        # zero-width space or a no-break space reads as a name it is not.
        ("pyri\ndine", "does not print"),
        ("pyridine\x00", "does not print"),
        ("pyri\u200bdine", "does not print"),
        ("acetic\u00a0acid", "does not print"),
        pytest.param("x" * 501, "at most 500 characters", id="501 characters"),
    ],
)
def test_a_compound_name_no_resolver_can_take_is_refused(op, name, match):
    with pytest.raises(ValidationError, match=match):
        query.Query.model_validate(_named(op, name))


def test_one_name_asked_twice_is_one_parameter():
    # Deduplicated by the name as written, so the executor resolves and matches it
    # once however many predicates ask for it.
    where = _NAMED["same_compound"] | {"compound": "acetic acid"}
    compiled = _compile(
        {
            "where": {
                "op": "or",
                "clauses": [
                    {"op": "exists", "path": "inputs.components", "where": where},
                    {"op": "exists", "path": "outcomes.products", "where": where},
                ],
            }
        }
    )
    assert [(p.op, p.compound) for p in compiled.structures] == [
        ("same_compound", "acetic acid")
    ]
    assert compiled.sql.count("$structure_0") == 2


@pytest.mark.parametrize(
    "model",
    [query.Substructure, query.Similarity, query.SameCompound, query.SameParent],
)
def test_the_published_schema_states_a_compound_name_s_bounds(model):
    # A client reading the schema -- the NL tool definition is one -- learns the
    # bounds there rather than from a refusal.
    (name, _) = model.model_json_schema()["properties"]["compound"]["anyOf"]
    assert name["minLength"] == 1
    assert name["maxLength"] == 500
    assert "whitespace" in name["description"]


def test_the_repair_a_compound_comparison_suggests_is_itself_valid():
    # Most chemical names are not identifiers, so the same_compound the refusal hands
    # back has to accept one.
    with pytest.raises(ValidationError, match="never a compound") as raised:
        query.Comparison.model_validate(
            {"op": "eq", "path": "smiles", "value": {"compound": "2-pyridone"}}
        )
    suggested = re.search(r'\{"op": "same_compound".*?\}', str(raised.value))
    assert suggested is not None
    repaired = query.SameCompound.model_validate(json.loads(suggested.group(0)))
    assert repaired.compound == "2-pyridone"


def _pivot_sql(body, pivot=None):
    return query.compile_query(query.Query.model_validate(body), pivot=pivot).sql


def _every_level(path):
    return pivot.table_name(path) if path in pivot.LEVELS else None


def test_exists_over_a_pivoted_level_becomes_a_semi_join():
    sql = _pivot_sql(
        {
            "where": {
                "op": "exists",
                "path": "workups",
                "where": {
                    "op": "eq",
                    "path": "type",
                    "value": {"literal": "EXTRACTION"},
                },
            }
        },
        pivot=_every_level,
    )
    # Spelled as IN at the row, which DuckDB plans as a plain hash semi-join, and
    # qualified on both sides: a pivot carries a reaction_id of its own, so an
    # unqualified outer reference would bind to the inner one.
    assert (
        "reactions.reaction_id IN (SELECT x0.reaction_id FROM pivot_workups AS x0 "
        "WHERE x0.reaction_id IS NOT NULL AND " in sql
    )
    assert "EXISTS" not in sql
    assert "x0.element.type" in sql
    assert "list_filter" not in sql


def test_forall_over_a_pivoted_level_becomes_a_negated_semi_join():
    sql = _pivot_sql(
        {
            "where": {
                "op": "forall",
                "path": "workups",
                "where": {
                    "op": "eq",
                    "path": "type",
                    "value": {"literal": "EXTRACTION"},
                },
            }
        },
        pivot=_every_level,
    )
    assert sql.count("NOT EXISTS (SELECT 1 FROM pivot_workups AS x0") == 1
    assert "NOT IN" not in sql
    assert "list_filter" not in sql


def test_a_nested_quantifier_joins_on_the_whole_ordinal_prefix():
    # The correctness point the ordinals exist for. Correlating a measurement to its
    # product on the reaction alone over-returned over ORD -- and dropping only the
    # outcome ordinal changed nothing at all, since the corpus is effectively
    # single-outcome, which is what made it look right.
    sql = _pivot_sql(
        {
            "where": {
                "op": "exists",
                "path": "outcomes.products",
                "where": {
                    "op": "and",
                    "clauses": [
                        {
                            "op": "eq",
                            "path": "is_desired_product",
                            "value": {"literal": True},
                        },
                        {
                            "op": "exists",
                            "path": "measurements",
                            "where": {
                                "op": "eq",
                                "path": "type",
                                "value": {"literal": "YIELD"},
                            },
                        },
                    ],
                },
            }
        },
        pivot=_every_level,
    )
    assert "FROM pivot_outcomes_products_measurements AS x1" in sql
    assert "x1.reaction_id = x0.reaction_id" in sql
    assert "x1.outcome_index = x0.outcome_index" in sql
    assert "x1.product_index = x0.product_index" in sql
    assert "list_filter" not in sql


def test_a_quantifier_inside_a_list_lambda_is_left_to_the_elements():
    # With the outer level unavailable there is no alias to correlate to, so the inner
    # quantifier compiles over the elements rather than against a pivot keyed by
    # nothing.
    sql = _pivot_sql(
        {
            "where": {
                "op": "exists",
                "path": "outcomes.products",
                "where": {
                    "op": "exists",
                    "path": "measurements",
                    "where": {
                        "op": "eq",
                        "path": "type",
                        "value": {"literal": "YIELD"},
                    },
                },
            }
        },
        pivot=lambda path: None,
    )
    assert "pivot_" not in sql
    assert sql.count("list_filter") == 2


def test_a_declined_body_leaves_no_parameters_behind():
    # The structure clause compiles -- and names its parameter -- before the nested
    # quantifier reaches a field the pruned type dropped. That name must not survive
    # the decline, or the query would carry a parameter nothing binds.
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "exists",
                    "path": "outcomes.products",
                    "where": {
                        "op": "and",
                        "clauses": [
                            {
                                "op": "substructure",
                                "path": "smiles",
                                "smarts": "c1ccncc1",
                            },
                            {
                                "op": "exists",
                                "path": "measurements",
                                "where": {
                                    "op": "eq",
                                    "path": "type",
                                    "value": {"literal": "YIELD"},
                                },
                            },
                        ],
                    },
                }
            }
        ),
        # The measurements level is refused -- a budget may do exactly this -- so the
        # inner quantifier declines, the outer body fails to resolve against the pruned
        # type, and the outer declines with it.
        pivot=lambda path: (
            None if path == "outcomes.products.measurements" else _every_level(path)
        ),
    )
    assert "pivot_" not in compiled.sql
    assert len(compiled.structures) == 1


def test_without_a_pivot_the_sql_is_unchanged():
    body = {
        "where": {
            "op": "exists",
            "path": "workups",
            "where": {
                "op": "eq",
                "path": "type",
                "value": {"literal": "EXTRACTION"},
            },
        }
    }
    assert _pivot_sql(body) == _pivot_sql(body, pivot=lambda path: None)


def test_a_declining_body_is_never_charged_for_a_pivot():
    # Supplying a pivot is what builds it, an unnest of the projection per level. A
    # body reaching a repeated field declines, so it must not ask for one first.
    asked = []

    def watched(path):
        asked.append(path)
        return _every_level(path)

    query.compile_query(
        query.Query.model_validate(
            {
                "where": {
                    "op": "exists",
                    "path": "workups",
                    "where": {
                        "op": "exists",
                        "path": "input.components",
                        "where": {
                            "op": "eq",
                            "path": "reaction_role",
                            "value": {"literal": "SOLVENT"},
                        },
                    },
                }
            }
        ),
        pivot=lambda path: (
            None if path == "workups.input.components" else watched(path)
        ),
    )
    # The inner level was refused, so the outer body could not resolve and the outer
    # level was never asked for -- which is what stops a declining query from paying
    # for a table it will not use.
    assert asked == []


def test_a_singular_struct_routes_to_its_ancestor_level_s_pivot():
    sql = _pivot_sql(
        {
            "where": {
                "op": "exists",
                "path": "outcomes.products.measurements.authentic_standard",
                "where": {"op": "not_null", "path": "smiles"},
            }
        },
        pivot=_every_level,
    )
    assert "FROM pivot_outcomes_products_measurements AS x0" in sql
    assert "x0.element.authentic_standard.smiles" in sql


# Reducing over a pivot rather than over the projection's lists


def _ranking(reducer="max"):
    return {
        "order_by": [
            {
                "key": {
                    "reduce": reducer,
                    "path": "outcomes.products.measurements.percentage.value",
                }
            }
        ]
    }


def test_a_reduction_reads_the_pivot_where_one_covers_its_level():
    sql = _pivot_sql(_ranking(), pivot=_every_level)
    assert "list_max(" not in sql
    assert (
        "(SELECT max(r0.element.percentage.value) "
        "FROM pivot_outcomes_products_measurements AS r0 "
        "WHERE r0.reaction_id = reactions.reaction_id)"
    ) in sql


def test_a_pivoted_reduction_correlates_to_the_reactions_it_reduces():
    # The pivot carries a reaction_id of its own, so an unqualified outer reference
    # would bind to the inner one and compare a column to itself, which is true of
    # every row and reduces the whole corpus for each reaction.
    sql = _pivot_sql(_ranking(), pivot=_every_level)
    assert "WHERE r0.reaction_id = reactions.reaction_id" in sql


def test_a_reduction_falls_back_to_the_list_aggregate_without_a_pivot():
    assert _pivot_sql(_ranking()) == _pivot_sql(_ranking(), pivot=lambda path: None)
    assert "list_max(" in _pivot_sql(_ranking())


def test_a_reduction_over_an_unpivoted_level_stays_on_the_projection():
    sql = _pivot_sql(
        _ranking(),
        pivot=lambda path: (
            None if path == "outcomes.products.measurements" else pivot.table_name(path)
        ),
    )
    assert "list_max(" in sql


@pytest.mark.parametrize("reducer", ["min", "max", "avg", "sum", "count"])
def test_every_reducer_routes_to_the_pivot(reducer):
    sql = _pivot_sql(_ranking(reducer), pivot=_every_level)
    assert f"SELECT {reducer}(r0.element.percentage.value)" in sql


def test_a_measure_reduces_over_the_pivot_too():
    sql = _pivot_sql(
        {
            "aggregate": {
                "measures": [
                    {
                        "fn": "avg",
                        "path": {
                            "reduce": "count",
                            "path": "outcomes.products.measurements.percentage.value",
                        },
                        "name": "measurements",
                    }
                ]
            }
        },
        pivot=_every_level,
    )
    assert "avg((SELECT count(r0.element.percentage.value)" in sql


# Reducing only the elements a filter keeps

_YIELD = {"op": "eq", "path": "type", "value": {"literal": "YIELD"}}


def _filtered(where=None, reducer="count"):
    key = {
        "reduce": reducer,
        "path": "outcomes.products.measurements.percentage.value",
    }
    if where is not None:
        key["where"] = where
    return {"order_by": [{"key": key}]}


def test_a_filtered_reduction_narrows_the_pivot_subquery():
    sql = _pivot_sql(_filtered(_YIELD), pivot=_every_level)
    assert (
        "WHERE r0.reaction_id = reactions.reaction_id AND r0.element.type = $literal_0"
    ) in sql


def test_a_filtered_reduction_narrows_the_list_before_reducing():
    # The filter binds the element, so it has to apply before the descent to the leaf:
    # filtering percentages could not see the type the question asks about.
    sql = _pivot_sql(_filtered(_YIELD))
    assert "list_filter(flatten(" in sql
    assert "lambda r0: r0.type = $literal_0" in sql
    assert sql.index("list_filter(flatten(") < sql.index("lambda x: x.percentage")


def test_an_unfiltered_reduction_reduces_every_element():
    # count filters the nulls whether or not a where narrows the elements, so the tell
    # is the bound variable rather than the presence of a list_filter.
    assert "lambda r0:" not in _pivot_sql(_filtered())


@pytest.mark.parametrize("name", ["thf", "acetic acid"])
def test_a_reduction_filter_may_name_a_compound(name):
    # The filter's own clauses collect parameters like any other predicate; a
    # predicate reaching the SQL unbound is an error rather than a wasted parameter.
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "order_by": [
                    {
                        "key": {
                            "reduce": "count",
                            "path": "inputs.components.amount.moles_moles",
                            "where": {
                                "op": "same_compound",
                                "path": "smiles",
                                "compound": name,
                            },
                        }
                    }
                ]
            }
        )
    )
    assert [(p.op, p.compound) for p in compiled.structures] == [
        ("same_compound", name)
    ]
    assert "$structure_0" in compiled.sql


@pytest.mark.parametrize("pivoted", [False, True])
def test_a_reduction_filter_cannot_quantify(pivoted):
    # Refused on both routes, so whether a filter compiles at all does not depend on
    # what artifacts the corpus happens to hold.
    with pytest.raises(query.QueryError, match="no level here to quantify over"):
        _pivot_sql(
            _filtered(
                {
                    "op": "exists",
                    "path": "identifiers",
                    "where": {"op": "not_null", "path": "value"},
                }
            ),
            pivot=_every_level if pivoted else None,
        )


def test_a_reduction_filter_needs_a_level_to_bind_to():
    # Every repeated path the projection holds reaches a named level, so this is only
    # reachable through a caller-supplied schema -- but a filter with nothing to bind
    # its paths to has to say so rather than resolve them against the row.
    schema = pa.schema(
        [
            pa.field("reaction_id", pa.string()),
            pa.field(
                "readings", pa.list_(pa.struct([pa.field("value", pa.float64())]))
            ),
        ]
    )
    with pytest.raises(query.QueryError, match="crosses none this grammar names"):
        query.compile_query(
            query.Query.model_validate(
                {
                    "order_by": [
                        {
                            "key": {
                                "reduce": "count",
                                "path": "readings.value",
                                "where": {"op": "not_null", "path": "value"},
                            }
                        }
                    ]
                }
            ),
            schema=schema,
        )


# Comparing compounds rather than spellings


def test_same_compound_compiles_to_a_bitmap_test():
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "same_compound",
                    "path": "smiles",
                    "smiles": "CC(=O)O",
                },
            }
        }
    )
    assert "get_bit" in compiled.sql
    assert [(p.op, p.pattern) for p in compiled.structures] == [
        ("same_compound", "CC(=O)O")
    ]


def test_same_compound_by_name_is_bound_rather_than_spelled():
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "same_compound",
                    "path": "smiles",
                    "compound": "pyridine",
                },
            }
        }
    )
    assert [(p.op, p.compound) for p in compiled.structures] == [
        ("same_compound", "pyridine")
    ]


@pytest.mark.parametrize(
    ("payload", "match"),
    [
        # Neither a smiles nor a compound, or both at once.
        ({"op": "same_compound", "path": "smiles"}, "not both"),
        (
            {
                "op": "same_compound",
                "path": "smiles",
                "smiles": "CC(=O)O",
                "compound": "pyridine",
            },
            "not both",
        ),
        (
            {"op": "same_compound", "path": "smiles", "smiles": "not a molecule"},
            "does not parse",
        ),
        # An empty molecule matches nothing and still costs a pass over the corpus.
        ({"op": "same_compound", "path": "smiles", "smiles": ""}, "no atoms"),
    ],
)
def test_a_malformed_same_compound_is_refused_before_compilation(payload, match):
    with pytest.raises(ValidationError, match=match):
        query.Query.model_validate(
            {"where": {"op": "exists", "path": "inputs.components", "where": payload}}
        )


def test_same_compound_needs_a_compound_smiles_column():
    # The hash lives beside a structure, and reaction_id has none.
    with pytest.raises(query.QueryError, match="applies to a compound"):
        _compile(
            {
                "where": {
                    "op": "same_compound",
                    "path": "reaction_id",
                    "smiles": "CC(=O)O",
                }
            }
        )


def test_same_parent_compiles_to_a_bitmap_test():
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "same_parent",
                    "path": "smiles",
                    "smiles": "CC(=O)O",
                },
            }
        }
    )
    assert "get_bit" in compiled.sql
    assert [(p.op, p.pattern) for p in compiled.structures] == [
        ("same_parent", "CC(=O)O")
    ]


def test_the_two_compound_operators_bind_separate_parameters():
    # They ask different questions of the same molecule, so one bitmap cannot serve
    # both however alike the predicates look.
    compiled = _compile(
        {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "and",
                    "clauses": [
                        {"op": "same_compound", "path": "smiles", "smiles": "CC(=O)O"},
                        {"op": "same_parent", "path": "smiles", "smiles": "CC(=O)O"},
                    ],
                },
            }
        }
    )
    assert [p.op for p in compiled.structures] == ["same_compound", "same_parent"]


@pytest.mark.parametrize(
    ("payload", "match"),
    [
        ({"op": "same_parent", "path": "smiles"}, "not both"),
        (
            {
                "op": "same_parent",
                "path": "smiles",
                "smiles": "CC(=O)O",
                "compound": "pyridine",
            },
            "not both",
        ),
        (
            {"op": "same_parent", "path": "smiles", "smiles": "not a molecule"},
            "does not parse",
        ),
        ({"op": "same_parent", "path": "smiles", "smiles": ""}, "no atoms"),
    ],
)
def test_a_malformed_same_parent_is_refused_before_compilation(payload, match):
    with pytest.raises(ValidationError, match=match):
        query.Query.model_validate(
            {"where": {"op": "exists", "path": "inputs.components", "where": payload}}
        )


def test_same_parent_needs_a_compound_smiles_column():
    with pytest.raises(query.QueryError, match="applies to a compound"):
        _compile(
            {
                "where": {
                    "op": "same_parent",
                    "path": "reaction_id",
                    "smiles": "CC(=O)O",
                }
            }
        )


# Aggregating over a repeated level


def _over(body, pivot=_every_level):
    return _pivot_sql(body, pivot=pivot)


_SOLVENT_COUNTS = {
    "aggregate": {
        "over": "inputs.components",
        "where": {"op": "eq", "path": "reaction_role", "value": {"literal": "SOLVENT"}},
        "group_by": ["smiles"],
        "measures": [{"fn": "count_distinct", "path": "reaction_id", "name": "n"}],
    },
    "order_by": [{"key": "n", "descending": True}],
    "limit": 3,
}


def test_an_aggregate_over_a_level_reads_the_pivot_rather_than_the_reactions():
    # The rows are elements, so the relation is the pivot and the group_by path is
    # relative to the element -- the shape "the most common solvent" needs, which no
    # grouping of reactions can express.
    sql = _over(_SOLVENT_COUNTS)
    assert "FROM pivot_inputs_components AS x0" in sql
    assert "x0.element.smiles" in sql
    assert 'count(DISTINCT x0.reaction_id) AS "n"' in sql
    assert "FROM reactions" not in sql


@pytest.mark.parametrize("fn", ["min", "max", "avg", "sum"])
def test_arithmetic_over_reaction_id_across_a_level_is_refused(fn):
    # reaction_id is the one path a level's rows carry outside the element; it is text,
    # so arithmetic over it is refused where it is compiled rather than where it runs.
    body = {
        "aggregate": {
            "over": "inputs.components",
            "group_by": ["smiles"],
            "measures": [{"fn": fn, "path": "reaction_id", "name": "n"}],
        }
    }
    with pytest.raises(query.QueryError, match=rf"reaction_id: {fn} needs a numeric"):
        _over(body)


@pytest.mark.parametrize("fn", ["min", "max"])
def test_the_extreme_day_over_a_level_reads_the_element(fn):
    # Over a level the measure's path is relative to the element, so the timestamp is
    # checked against the element's type rather than the reaction's.
    sql = _over(
        {
            "aggregate": {
                "over": "provenance.record_modified",
                "measures": [{"fn": fn, "path": "time.timestamp", "name": "edited"}],
            }
        }
    )
    assert f'{fn}(CAST(x0.element.time.timestamp AS DATE)) AS "edited"' in sql


@pytest.mark.parametrize("fn", ["sum", "avg"])
def test_adding_days_over_a_level_is_refused(fn):
    body = {
        "aggregate": {
            "over": "provenance.record_modified",
            "measures": [{"fn": fn, "path": "time.timestamp", "name": "edited"}],
        }
    }
    with pytest.raises(
        query.QueryError, match=rf"time\.timestamp: {fn} needs a numeric column"
    ):
        _over(body)


def test_a_group_column_over_a_level_is_named_by_the_path_as_written():
    # The expression reads from the element's alias, and the column is named by the
    # path the query wrote, which is relative to the element.
    sql = _over(_SOLVENT_COUNTS)
    assert sql.startswith('SELECT x0.element.smiles AS "smiles", ')


def test_the_aggregate_s_where_filters_the_elements_not_the_reactions():
    sql = _over(_SOLVENT_COUNTS)
    assert "WHERE x0.element.reaction_role = $literal_0" in sql
    assert "EXISTS" not in sql


def test_the_query_s_where_still_selects_reactions():
    # Two filters because there are two things to filter, and neither can say what the
    # other says: the elements grouped, and whose elements are counted.
    sql = _over(
        _SOLVENT_COUNTS
        | {
            "where": {
                "op": "gt",
                "path": "conditions.temperature.setpoint_kelvin",
                "value": {"literal": 350},
            }
        }
    )
    assert "x0.element.reaction_role = $literal_0" in sql
    assert (
        "EXISTS (SELECT 1 FROM reactions WHERE reactions.reaction_id = x0.reaction_id"
        in sql
    )
    assert "setpoint_kelvin > $literal_1" in sql


def test_a_quantifier_in_the_reaction_filter_does_not_take_the_grouped_alias():
    # Both relations are the same pivot, so a shared alias would leave the inner
    # correlation binding to the rows being grouped.
    sql = _over(
        _SOLVENT_COUNTS
        | {
            "where": {
                "op": "exists",
                "path": "inputs.components",
                "where": {
                    "op": "eq",
                    "path": "reaction_role",
                    "value": {"literal": "CATALYST"},
                },
            }
        }
    )
    assert "reactions.reaction_id IN (SELECT x1.reaction_id FROM" in sql
    assert "AS x0" in sql


def test_grouping_elements_needs_a_pivot_for_the_level():
    # No fallback: reaching the elements without one is UNNEST in a FROM clause, which
    # is the spelling this grammar exists to make unwritable.
    with pytest.raises(query.QueryError, match="does not hold"):
        _over(_SOLVENT_COUNTS, pivot=lambda path: None)


def test_over_must_name_a_repeated_level():
    with pytest.raises(query.QueryError, match="no such level"):
        _over(
            {
                "aggregate": {
                    "over": "conditions.temperature.setpoint_kelvin",
                    "measures": [{"fn": "count", "name": "n"}],
                }
            }
        )


def test_over_names_the_level_itself_not_a_field_below_it():
    # reach() descends singular fields past a level, which a quantifier wants and this
    # cannot use: the rows would be that struct rather than the level named.
    with pytest.raises(query.QueryError, match="descends past"):
        _over(
            {
                "aggregate": {
                    "over": "outcomes.products.measurements.authentic_standard",
                    "measures": [{"fn": "count", "name": "n"}],
                }
            }
        )


def test_an_element_filter_without_a_level_is_refused():
    with pytest.raises(ValidationError, match="needs an over"):
        query.Query.model_validate(
            {
                "aggregate": {
                    "where": {"op": "not_null", "path": "reaction_id"},
                    "measures": [{"fn": "count", "name": "n"}],
                }
            }
        )


def test_a_reduction_is_refused_where_the_rows_are_already_elements():
    # A reduction folds a reaction's own list to one value; a row that is already one
    # element has no list to fold.
    with pytest.raises(query.QueryError, match="already elements"):
        _over(
            {
                "aggregate": {
                    "over": "outcomes.products",
                    "measures": [
                        {
                            "fn": "max",
                            "path": {
                                "reduce": "max",
                                "path": "outcomes.products.measurements."
                                "percentage.value",
                            },
                            "name": "n",
                        }
                    ],
                }
            }
        )


def test_the_elements_being_grouped_cannot_be_quantified_over():
    # Load-bearing, not incidental: a pivot prunes the repeated fields from its element
    # type, so an aggregate's own filter can never bind a variable. That is what lets it
    # and the reaction filter compile at the same depth without their aliases colliding.
    with pytest.raises(query.QueryError, match="no level here to quantify over"):
        _over(
            {
                "aggregate": {
                    "over": "outcomes.products",
                    "where": {
                        "op": "exists",
                        "path": "measurements",
                        "where": {
                            "op": "eq",
                            "path": "type",
                            "value": {"literal": "YIELD"},
                        },
                    },
                    "measures": [{"fn": "count", "name": "n"}],
                }
            }
        )


def test_both_filters_allocate_structure_parameters_apart():
    # They append to one list, so a name taken by the element filter is not offered to
    # the reaction filter -- two bitmaps bound under one name would silently be one.
    compiled = query.compile_query(
        query.Query.model_validate(
            {
                "aggregate": {
                    "over": "inputs.components",
                    "where": {
                        "op": "substructure",
                        "path": "smiles",
                        "smarts": "c1ccccc1",
                    },
                    "group_by": ["smiles"],
                    "measures": [{"fn": "count", "name": "n"}],
                },
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": {
                        "op": "substructure",
                        "path": "smiles",
                        "smarts": "[Pd]",
                    },
                },
            }
        ),
        pivot=_every_level,
    )
    names = [parameter.name for parameter in compiled.structures]
    assert len(names) == 2
    assert len(set(names)) == 2


def test_a_quantifier_buried_in_the_element_filter_is_found_too():
    # Reached through a not, an and, or an or, so the message does not depend on where
    # in the clause tree the quantifier sits.
    with pytest.raises(query.QueryError, match="no level here to quantify over"):
        _over(
            {
                "aggregate": {
                    "over": "outcomes.products",
                    "where": {
                        "op": "not",
                        "clause": {
                            "op": "exists",
                            "path": "measurements",
                            "where": {
                                "op": "eq",
                                "path": "type",
                                "value": {"literal": "YIELD"},
                            },
                        },
                    },
                    "measures": [{"fn": "count", "name": "n"}],
                }
            }
        )


_YEAR = [
    {"op": "ge", "path": "first_commit.timestamp", "value": {"literal": "2022-01-01"}},
    {"op": "lt", "path": "first_commit.timestamp", "value": {"literal": "2023-01-01"}},
]
_HOT = {
    "op": "gt",
    "path": "conditions.temperature.setpoint_kelvin",
    "value": {"literal": 350},
}
_SEMI_JOIN = (
    "reactions.reaction_id IN (SELECT reaction_id FROM arrivals "
    "WHERE reaction_id IS NOT NULL AND "
)


class TestFirstCommitRouting:
    def test_the_schema_a_model_reads_names_first_commit(self):
        assert query.SCHEMA.names == [*query.TABLE_SCHEMA.names, "first_commit"]
        assert "first_commit" not in query.TABLE_SCHEMA.names

    def test_a_query_not_naming_it_reads_the_reactions_alone(self):
        compiled = _compile({"where": _HOT})
        assert query.HISTORY_TABLE not in compiled.sql

    def test_a_conjunction_of_its_filters_is_one_semi_join(self):
        compiled = _compile({"where": {"op": "and", "clauses": [_HOT, *_YEAR]}})
        assert compiled.sql.count(_SEMI_JOIN) == 1
        assert " JOIN " not in compiled.sql
        sql.validate(compiled.sql, parameters=compiled.literals)

    def test_a_filter_under_or_or_not_is_a_semi_join_of_its_own(self):
        compiled = _compile(
            {
                "where": {
                    "op": "or",
                    "clauses": [_HOT, {"op": "not", "clause": _YEAR[0]}, _YEAR[1]],
                }
            }
        )
        assert compiled.sql.count(_SEMI_JOIN) == 2
        assert f"(NOT {_SEMI_JOIN}" in compiled.sql
        sql.validate(compiled.sql, parameters=compiled.literals)

    def test_a_null_check_is_routed_like_a_comparison(self):
        compiled = _compile(
            {
                "where": {
                    "op": "and",
                    "clauses": [_HOT, {"op": "not_null", "path": "first_commit.sha"}],
                }
            }
        )
        assert compiled.sql.count(_SEMI_JOIN) == 1
        sql.validate(compiled.sql, parameters=compiled.literals)

    @pytest.mark.parametrize(
        "payload",
        [
            {
                "aggregate": {
                    "group_by": ["first_commit.dataset_id"],
                    "measures": [{"fn": "count", "name": "reactions"}],
                }
            },
            {
                "aggregate": {
                    "measures": [
                        {"fn": "max", "path": "first_commit.timestamp", "name": "last"}
                    ]
                }
            },
            {"order_by": [{"key": "first_commit.timestamp", "descending": True}]},
        ],
        ids=["group_by", "measure", "order_by"],
    )
    def test_reading_it_on_the_row_joins_it(self, payload):
        compiled = _compile(
            {**payload, "where": {"op": "and", "clauses": [_HOT, *_YEAR]}}
        )
        assert "FROM reactions JOIN arrivals USING (reaction_id)" in compiled.sql
        # Joined, its filters read the row rather than semi-joining again.
        assert _SEMI_JOIN not in compiled.sql
        sql.validate(compiled.sql, parameters=compiled.literals)

    @pytest.mark.parametrize(
        "payload",
        [
            {"where": _YEAR[0]},
            {"where": {"op": "or", "clauses": [_HOT, _YEAR[0]]}},
            {"order_by": [{"key": "first_commit.timestamp"}]},
        ],
        ids=["filter", "nested", "order_by"],
    )
    def test_refused_where_the_corpus_holds_none(self, payload):
        with pytest.raises(query.QueryError, match="holds no arrivals"):
            _compile(payload, history=None)

    def test_a_measure_named_like_it_is_not_a_path_to_it(self):
        # An aggregated query orders by a measure name or a group_by path, so a key
        # spelled first_commit names the measure and reads no first commit.
        compiled = _compile(
            {
                "aggregate": {"measures": [{"fn": "count", "name": "first_commit"}]},
                "order_by": [{"key": "first_commit"}],
            },
            history=None,
        )
        assert query.HISTORY_TABLE not in compiled.sql

    def test_the_relation_has_to_be_an_identifier(self):
        with pytest.raises(query.QueryError, match="history is not an identifier"):
            _compile({"where": _YEAR[0]}, history="arrivals, range(10)")

    def test_a_filter_on_elements_keeps_its_semi_join_on_the_reactions(self):
        compiled = _compile(
            {
                "where": _YEAR[0],
                "aggregate": {
                    "over": "inputs.components",
                    "group_by": ["reaction_role"],
                    "measures": [{"fn": "count", "name": "components"}],
                },
            },
            pivot=lambda path: f"pivot_{path.replace('.', '_')}",
        )
        # S608: the SQL a compilation is expected to contain, never run.
        expected = (
            "EXISTS (SELECT 1 FROM reactions WHERE reactions.reaction_id = "  # noqa: S608
            f"x0.reaction_id AND {_SEMI_JOIN}"
        )
        assert expected in compiled.sql


_DAY = "CAST(first_commit.timestamp AS DATE)"
_COUNT_REACTIONS = {"fn": "count_distinct", "path": "reaction_id", "name": "reactions"}


class TestFirstCommitsAlone:
    # S608: the SQL a compilation is expected to equal, never run.
    @pytest.mark.parametrize(
        ("payload", "expected"),
        [
            (
                {"where": {"op": "and", "clauses": _YEAR}},
                "SELECT reaction_id FROM arrivals WHERE "  # noqa: S608
                f"(({_DAY} >= $literal_0 AND {_DAY} < $literal_1))",
            ),
            (
                {
                    "where": {"op": "and", "clauses": _YEAR},
                    "aggregate": {"measures": [{"fn": "count", "name": "reactions"}]},
                },
                'SELECT count(*) AS "reactions" FROM arrivals WHERE '  # noqa: S608
                f"(({_DAY} >= $literal_0 AND {_DAY} < $literal_1))",
            ),
            (
                {
                    "aggregate": {
                        "group_by": ["first_commit.dataset_id"],
                        "measures": [_COUNT_REACTIONS],
                    },
                    "order_by": [{"key": "reactions", "descending": True}],
                    "limit": 5,
                },
                'SELECT first_commit.dataset_id AS "first_commit.dataset_id", '
                'count(DISTINCT reaction_id) AS "reactions" FROM arrivals '
                'GROUP BY 1 ORDER BY "reactions" DESC LIMIT 5',
            ),
            (
                {
                    "aggregate": {
                        "measures": [
                            {
                                "fn": "min",
                                "path": "first_commit.timestamp",
                                "name": "earliest",
                            }
                        ]
                    }
                },
                f'SELECT min({_DAY}) AS "earliest" FROM arrivals',  # noqa: S608
            ),
            (
                {
                    "where": {
                        "op": "or",
                        "clauses": [
                            {"op": "not", "clause": _YEAR[0]},
                            {
                                "op": "eq",
                                "path": "reaction_id",
                                "value": {"literal": "ord-1"},
                            },
                        ],
                    },
                    "order_by": [
                        {"key": "first_commit.timestamp", "descending": True},
                        {"key": "reaction_id"},
                    ],
                    "limit": 3,
                },
                "SELECT reaction_id FROM arrivals WHERE "  # noqa: S608
                f"((NOT ({_DAY} >= $literal_0)) OR reaction_id = $literal_1) "
                f"ORDER BY {_DAY} DESC, reaction_id LIMIT 3",
            ),
            (
                {"where": {"op": "is_null", "path": "first_commit.sha"}},
                "SELECT reaction_id FROM arrivals WHERE (first_commit.sha IS NULL)",
            ),
        ],
        ids=["filter", "count", "group_by", "measure", "negated", "null_check"],
    )
    def test_a_query_reading_nothing_else_reads_them_alone(self, payload, expected):
        compiled = _compile(payload)
        assert compiled.sql == expected
        sql.validate(compiled.sql, parameters=compiled.literals)

    def test_orders_by_a_measure_named_like_it_through_its_alias(self):
        # An aggregated query orders by its output columns, so this key names the
        # measure, quoted as the SELECT aliased it, beside a column it shadows.
        compiled = _compile(
            {
                "aggregate": {
                    "group_by": ["first_commit.dataset_id"],
                    "measures": [{"fn": "count", "name": "first_commit"}],
                },
                "order_by": [{"key": "first_commit", "descending": True}],
            }
        )
        assert compiled.sql == (
            'SELECT first_commit.dataset_id AS "first_commit.dataset_id", '
            'count(*) AS "first_commit" FROM arrivals GROUP BY 1 '
            'ORDER BY "first_commit" DESC'
        )
        sql.validate(compiled.sql, parameters=compiled.literals)

    @pytest.mark.parametrize(
        "payload",
        [
            {"where": {"op": "and", "clauses": [_HOT, *_YEAR]}},
            {"where": {"op": "or", "clauses": [_HOT, _YEAR[0]]}},
            {
                "where": {"op": "not", "clause": _HOT},
                "order_by": [{"key": "first_commit.timestamp"}],
            },
            {
                "where": _YEAR[0],
                "order_by": [{"key": "conditions.temperature.setpoint_kelvin"}],
            },
            {
                "aggregate": {
                    "group_by": ["dataset_id", "first_commit.dataset_id"],
                    "measures": [_COUNT_REACTIONS],
                }
            },
            {
                "where": _YEAR[0],
                "aggregate": {
                    "measures": [
                        {
                            "fn": "max",
                            "path": "conditions.temperature.setpoint_kelvin",
                            "name": "hottest",
                        }
                    ]
                },
            },
            {
                "where": {
                    "op": "and",
                    "clauses": [
                        _YEAR[0],
                        {
                            "op": "exists",
                            "path": "inputs.components",
                            "where": {
                                "op": "eq",
                                "path": "smiles",
                                "value": {"literal": "CCO"},
                            },
                        },
                    ],
                }
            },
            {
                "where": _YEAR[0],
                "order_by": [
                    {
                        "key": {
                            "reduce": "max",
                            "path": "outcomes.products.measurements.percentage.value",
                        }
                    }
                ],
            },
            {
                "where": _YEAR[0],
                "aggregate": {
                    "measures": [
                        {
                            "fn": "max",
                            "path": {
                                "reduce": "max",
                                "path": (
                                    "outcomes.products.measurements.percentage.value"
                                ),
                            },
                            "name": "best",
                        }
                    ]
                },
            },
        ],
        ids=[
            "and",
            "or",
            "not",
            "order_by",
            "group_by",
            "measure",
            "quantifier",
            "reduced_order",
            "reduced_measure",
        ],
    )
    def test_a_query_reading_the_projection_too_reads_the_reactions(self, payload):
        compiled = _compile(payload)
        assert re.search(r"\bFROM reactions\b", compiled.sql)
        sql.validate(compiled.sql, parameters=compiled.literals)

    @pytest.mark.parametrize(
        "payload",
        [
            {"where": {"op": "eq", "path": "reaction_id", "value": {"literal": "x"}}},
            {
                "aggregate": {"measures": [{"fn": "count", "name": "first_commit"}]},
                "order_by": [{"key": "first_commit"}],
            },
        ],
        ids=["reaction_id", "measure_name"],
    )
    def test_a_query_naming_no_first_commit_reads_the_reactions_alone(self, payload):
        compiled = _compile(payload)
        assert re.search(r"\bFROM reactions\b", compiled.sql)
        assert query.HISTORY_TABLE not in compiled.sql

    def test_a_relation_of_elements_is_never_left_for_them(self):
        compiled = _compile(
            {
                "where": _YEAR[0],
                "aggregate": {
                    "over": "inputs.components",
                    "measures": [_COUNT_REACTIONS],
                },
            },
            pivot=lambda path: f"pivot_{path.replace('.', '_')}",
        )
        # S608: the SQL a compilation is expected to equal, never run.
        assert compiled.sql == (
            'SELECT count(DISTINCT x0.reaction_id) AS "reactions" '  # noqa: S608
            "FROM pivot_inputs_components AS x0 WHERE EXISTS (SELECT 1 FROM reactions "
            "WHERE reactions.reaction_id = x0.reaction_id AND "
            f"{_SEMI_JOIN}{_DAY} >= $literal_0))"
        )


class TestHistoryRoute:
    @pytest.mark.parametrize(
        ("payload", "route"),
        [
            ({"where": _HOT}, None),
            (
                {
                    "aggregate": {
                        "measures": [{"fn": "count", "name": "first_commit"}]
                    },
                    "order_by": [{"key": "first_commit"}],
                },
                None,
            ),
            ({"where": {"op": "and", "clauses": _YEAR}}, "alone"),
            (
                {
                    "aggregate": {
                        "group_by": ["first_commit.dataset_id"],
                        "measures": [_COUNT_REACTIONS],
                    }
                },
                "alone",
            ),
            (
                {"where": _HOT, "order_by": [{"key": "first_commit.timestamp"}]},
                "joined",
            ),
            (
                {
                    "where": {"op": "and", "clauses": [_HOT, *_YEAR]},
                    "aggregate": {
                        "group_by": ["first_commit.dataset_id"],
                        "measures": [{"fn": "count", "name": "reactions"}],
                    },
                },
                "joined",
            ),
            ({"where": {"op": "and", "clauses": [_HOT, *_YEAR]}}, "semi-joined"),
            (
                {
                    "where": {
                        "op": "or",
                        "clauses": [_HOT, {"op": "not", "clause": _YEAR[0]}],
                    }
                },
                "semi-joined",
            ),
            (
                {
                    "where": {
                        "op": "and",
                        "clauses": [
                            _HOT,
                            {"op": "not_null", "path": "first_commit.sha"},
                        ],
                    }
                },
                "semi-joined",
            ),
        ],
        ids=[
            "unnamed",
            "measure_name",
            "alone_filter",
            "alone_group_by",
            "joined_order_by",
            "joined_group_by",
            "semi_joined_and",
            "semi_joined_or_not",
            "semi_joined_null_check",
        ],
    )
    def test_records_how_the_sql_reads_the_arrivals(self, payload, route):
        assert _compile(payload).history_route == route

    def test_a_measure_named_like_the_relation_reads_none(self):
        # The alias spells the relation's name in the SQL without reading it.
        compiled = _compile(
            {"aggregate": {"measures": [{"fn": "count", "name": "arrivals"}]}}
        )
        assert f'"{query.HISTORY_TABLE}"' in compiled.sql
        assert compiled.history_route is None

    def test_a_filter_over_a_relation_of_elements_is_semi_joined(self):
        compiled = _compile(
            {
                "where": _YEAR[0],
                "aggregate": {
                    "over": "inputs.components",
                    "measures": [_COUNT_REACTIONS],
                },
            },
            pivot=lambda path: f"pivot_{path.replace('.', '_')}",
        )
        assert compiled.history_route == "semi-joined"

    def test_reads_none_where_the_corpus_holds_none(self):
        assert _compile({"where": _HOT}, history=None).history_route is None


_PIVOT = {"pivot": lambda path: f"pivot_{path.replace('.', '_')}"}
_PYRIDINE = {"op": "substructure", "path": "smiles", "smarts": "c1ccncc1"}
_REACTANT = {"op": "eq", "path": "reaction_role", "value": {"literal": "REACTANT"}}


class TestStructureOffsets:
    def test_a_row_level_exists_reads_its_pivot_rows_offset(self):
        compiled = _compile(
            {
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": {"op": "and", "clauses": [_PYRIDINE, _REACTANT]},
                }
            },
            **_PIVOT,
        )
        # The index declines a structure beside a field no index row carries, so this
        # lands on the pivot. An offset left bare binds to the reaction outside the
        # IN, whose dataset is not the pivot row's.
        assert "(x0.element.structure_id + x0.structure_offset)" in compiled.sql
        assert " + structure_offset)" not in compiled.sql

    def test_a_nested_exists_reads_its_own_pivot_rows_offset(self):
        compiled = _compile(
            {
                "where": {
                    "op": "exists",
                    "path": "outcomes",
                    "where": {
                        "op": "exists",
                        "path": "products",
                        "where": _PYRIDINE,
                    },
                }
            },
            **_PIVOT,
        )
        assert "(x1.element.structure_id + x1.structure_offset)" in compiled.sql
        assert " + structure_offset)" not in compiled.sql

    def test_a_forall_reads_its_pivot_rows_offset(self):
        compiled = _compile(
            {
                "where": {
                    "op": "forall",
                    "path": "inputs.components",
                    "where": {"op": "or", "clauses": [_PYRIDINE, _REACTANT]},
                }
            },
            **_PIVOT,
        )
        assert "(x0.element.structure_id + x0.structure_offset)" in compiled.sql

    def test_a_reduction_reads_its_pivot_rows_offset(self):
        compiled = _compile(
            {"where": {"op": "reaction_smarts", "smarts": "C(=O)O.N>>C(=O)N"}},
            **_PIVOT,
        )
        assert "(r0.element.structure_id + r0.structure_offset)" in compiled.sql
        assert " + structure_offset)" not in compiled.sql

    def test_an_element_filter_reads_its_pivot_rows_offset(self):
        compiled = _compile(
            {
                "aggregate": {
                    "over": "inputs.components",
                    "where": _PYRIDINE,
                    "measures": [{"fn": "count", "name": "components"}],
                }
            },
            **_PIVOT,
        )
        assert "(x0.element.structure_id + x0.structure_offset)" in compiled.sql
        assert " + structure_offset)" not in compiled.sql

    def test_the_projections_lists_read_the_reactions_offset(self):
        compiled = _compile(
            {
                "where": {
                    "op": "exists",
                    "path": "inputs.components",
                    "where": {"op": "and", "clauses": [_PYRIDINE, _REACTANT]},
                }
            }
        )
        assert "(e0.structure_id + structure_offset)" in compiled.sql
        sql.validate(
            compiled.sql,
            parameters={**compiled.literals, "structure_0": "1"},
            schema=query.executable_schema(),
        )

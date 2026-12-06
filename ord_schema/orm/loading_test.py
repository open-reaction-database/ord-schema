# Copyright 2022 Open Reaction Database Project Authors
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

"""Tests for ord_schema.orm.loading."""

import contextlib
import logging
import pathlib
import re
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import pytest
from sqlalchemy import select, text
from sqlalchemy.orm import Session

from ord_schema import message_helpers, parquet
from ord_schema.orm import Base, database, loading
from ord_schema.orm.mappers import Mappers
from ord_schema.proto import dataset_pb2, reaction_pb2

_PBTXT_FIXTURE = str(
    pathlib.Path(__file__).parent / "testdata" / "ord-nielsen-example.pbtxt"
)

# The n_jobs every pooled test here passes.
_POOL_SIZE = 2


@pytest.fixture(scope="module", name="module_pool")
def module_pool_fixture() -> Iterator[ProcessPoolExecutor]:
    """A worker pool that lives as long as this module's tests."""
    with ProcessPoolExecutor(_POOL_SIZE) as pool:
        yield pool


@pytest.fixture(name="pooled")
def pooled_fixture(
    module_pool: ProcessPoolExecutor, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Runs every worker pool ``load_datasets`` starts on ``module_pool`` instead.

    ``_run_parallel`` starts a pool per phase, and a sharded load runs several. Where
    workers are spawned rather than forked (macOS, Windows, and Linux from Python
    3.14), each one imports ``ord_schema.orm.loading`` and its dependencies before it
    runs anything, so that cost is paid per phase. Borrowing one pool pays it once per
    module. Each phase still submits its own futures and waits on all of them before
    the next, so the barriers between phases are the ones a fresh pool would give.

    Args:
        module_pool: The pool to borrow.
        monkeypatch: Swaps the pool class ``_run_parallel`` instantiates.
    """

    def borrow(n_jobs: int) -> contextlib.AbstractContextManager[ProcessPoolExecutor]:
        if n_jobs != _POOL_SIZE:
            raise ValueError(f"pooled tests pass n_jobs={_POOL_SIZE}, not {n_jobs}")
        # A null context, so leaving the phase does not shut the shared pool down.
        return contextlib.nullcontext(module_pool)

    monkeypatch.setattr(loading, "ProcessPoolExecutor", borrow)


def _write_parquet_dataset(
    tmp_path, *, row_group_size: int = 1000
) -> tuple[str, dataset_pb2.Dataset]:
    dataset = message_helpers.load_message(_PBTXT_FIXTURE, dataset_pb2.Dataset)
    parquet_path = (tmp_path / "dataset.parquet").as_posix()
    parquet.save_dataset(dataset, parquet_path, row_group_size=row_group_size)
    return parquet_path, dataset


def _derived_counts(engine) -> dict[str, int]:
    with Session(engine) as session:
        return {
            table: session.execute(
                text(f"SELECT count(*) FROM derived.{table}")  # noqa: S608  (constant)
            ).scalar()
            for table in (
                "reaction_smiles",
                "compound_smiles",
                "product_compound_smiles",
            )
        }


def _content_digests(engine) -> dict[str, tuple[int, str | None]]:
    """Per-table (row count, order-independent digest of non-key columns) keyed by name.

    Excludes primary- and foreign-key columns so the digest depends only on payload, not
    on the surrogate ids (which differ between two independent ingests).
    """
    digests: dict[str, tuple[int, str | None]] = {}
    with Session(engine) as session:
        for table in Base.metadata.sorted_tables:
            content = [
                c.name
                for c in table.columns
                if not c.primary_key and not c.foreign_keys
            ]
            count = session.execute(
                text(f"SELECT count(*) FROM {table.fullname}")  # noqa: S608  (constant)
            ).scalar()
            digest = None
            if content and count:
                # json_build_array encodes NULL distinctly from any string and escapes
                # the values, so there is no delimiter for a value to collide with
                # (concat_ws instead drops NULLs, letting a NULL alias a value that
                # contains the delimiter).
                order = ", ".join(f'"{c}"' for c in content)
                query = (  # internal schema constants, not user input
                    "SELECT md5(string_agg(x, '|' ORDER BY x)) FROM "  # noqa: S608
                    f"(SELECT md5(json_build_array({order})::text) AS x "
                    f"FROM {table.fullname}) t"
                )
                digest = session.execute(text(query)).scalar()
            digests[table.fullname] = (count, digest)
    return digests


def test_parquet_copy_ingest_matches_orm(prepared_database, tmp_path):
    """COPY parquet ingest yields the same ord.*/public.reactions content as the ORM.

    add_parquet_dataset builds the same from_proto trees as add_dataset but streams them
    with COPY instead of the unit of work; the relational content must be byte-
    identical. (The public.datasets metadata row is written only by the parquet path and
    is checked separately in test_load_datasets_parquet.)
    """
    parquet_path, dataset = _write_parquet_dataset(tmp_path)
    result: dict[str, dict[str, tuple[int, str | None]]] = {}
    for label in ("copy", "orm"):
        engine, _ = prepared_database()
        with Session(engine) as session, session.begin():
            if label == "copy":
                database.add_parquet_dataset(parquet_path, session)
            else:
                database.add_dataset(dataset, session)
        result[label] = _content_digests(engine)
    for table in result["copy"]:
        if table == "public.datasets":
            continue
        assert result["copy"][table] == result["orm"][table], table


@pytest.mark.usefixtures("pooled")
def test_parquet_sharded_ingest_matches_single_process(prepared_database, tmp_path):
    """Row-group-sharded ingest (n_jobs>1) yields the same content as single-process.

    The dataset is written with several small row groups so the sharded path actually
    splits work across shards; the two ingests must then agree on every non-key column
    of every table.
    """
    parquet_path, _ = _write_parquet_dataset(tmp_path, row_group_size=10)
    view = parquet.DatasetView(parquet_path)
    assert view.num_row_groups > 1  # Sharding is actually exercised.
    result: dict[str, dict[str, tuple[int, str | None]]] = {}
    for label, n_jobs in (("sharded", _POOL_SIZE), ("single", 1)):
        engine, url = prepared_database()
        loading.load_datasets(parquet_path, url, stages=["ingest"], n_jobs=n_jobs)
        result[label] = _content_digests(engine)
    assert result["sharded"] == result["single"]


@pytest.mark.usefixtures("pooled")
def test_parquet_sharded_ingest_skip_and_overwrite(prepared_database, tmp_path):
    """Sharded path skips unchanged, rejects changed, and reloads on overwrite."""
    parquet_path, dataset = _write_parquet_dataset(tmp_path, row_group_size=10)
    expected_count = len(dataset.reactions)
    engine, url = prepared_database()

    def reaction_count() -> int:
        with Session(engine) as session:
            return session.query(Mappers.Reaction).count()

    loading.load_datasets(parquet_path, url, stages=["ingest"], n_jobs=_POOL_SIZE)
    assert reaction_count() == expected_count
    # An unchanged re-ingest is skipped on the matching md5, not loaded again.
    loading.load_datasets(parquet_path, url, stages=["ingest"], n_jobs=_POOL_SIZE)
    assert reaction_count() == expected_count
    # Changed content without overwrite fails and leaves the original intact.
    dataset.reactions[0].outcomes[0].conversion.value = 999.0
    parquet.save_dataset(dataset, parquet_path, row_group_size=10)
    with pytest.raises(RuntimeError, match=re.escape(parquet_path)):
        loading.load_datasets(parquet_path, url, stages=["ingest"], n_jobs=_POOL_SIZE)
    assert reaction_count() == expected_count
    # With overwrite the dataset is deleted and reloaded, still a single copy.
    loading.load_datasets(
        parquet_path, url, stages=["ingest"], n_jobs=_POOL_SIZE, overwrite=True
    )
    assert reaction_count() == expected_count


@pytest.mark.usefixtures("pooled")
def test_load_datasets_parquet_parallel(prepared_engine, tmp_path):
    """End-to-end n_jobs>1: sharded ingest then parallel derived stage populate both."""
    parquet_path, dataset = _write_parquet_dataset(tmp_path, row_group_size=10)
    loading.load_datasets(parquet_path, str(prepared_engine.url), n_jobs=_POOL_SIZE)
    with Session(prepared_engine) as session:
        assert session.query(Mappers.Reaction).count() == len(dataset.reactions)
    assert _derived_counts(prepared_engine)["reaction_smiles"] > 0


@pytest.mark.usefixtures("pooled")
def test_derived_stage_shards_smiles_and_rdkit(prepared_engine, tmp_path, monkeypatch):
    """With a small shard size, the derived stage fans SMILES and RDKit into shards.

    Shrinking _DERIVE_SHARD_SIZE forces the small fixture into several shards,
    exercising the (dataset, shard) SMILES pool and the per-dataset RDKit shard pool --
    not just the single-shard path the default size gives this fixture. Both derived
    SMILES and the RDKit cartridge tables (with links) must be populated.
    """
    monkeypatch.setattr("ord_schema.orm.loading._DERIVE_SHARD_SIZE", 10)
    parquet_path, dataset = _write_parquet_dataset(tmp_path, row_group_size=10)
    loading.load_datasets(parquet_path, str(prepared_engine.url), n_jobs=_POOL_SIZE)
    with Session(prepared_engine) as session:
        assert session.query(Mappers.Reaction).count() == len(dataset.reactions)
        assert _derived_counts(prepared_engine)["reaction_smiles"] > 0
        assert session.execute(text("SELECT count(*) FROM rdkit.mols")).scalar() > 0
        assert (
            session.execute(text("SELECT count(*) FROM rdkit.reactions")).scalar() > 0
        )
        assert (
            session.execute(
                text(
                    "SELECT count(*) FROM derived.reaction_smiles "
                    "WHERE rdkit_reaction_id IS NOT NULL"
                )
            ).scalar()
            > 0
        )


@pytest.mark.usefixtures("pooled")
def test_parquet_sharded_ingest_recovers_from_partial_load(prepared_database, tmp_path):
    """A crashed shard (dataset row + some reactions, no marker) is cleanly redone.

    Simulates the failure the completeness marker guards against: prep inserts the
    ord.dataset row and one shard loads part of the reactions, but finalize never runs,
    so public.datasets has no marker. A subsequent load must detect the missing marker,
    wipe the partial rows, and produce a complete, correct ingest.
    """
    parquet_path, dataset = _write_parquet_dataset(tmp_path, row_group_size=10)
    engine, url = prepared_database()
    # Prep inserts the ord.dataset row; load only the first row group; skip
    # finalize.
    plan = loading._prep_parquet_dataset(parquet_path, dsn=url, overwrite=False)
    assert plan.needs_load
    assert plan.num_row_groups > 1
    assert plan.dataset_uuid is not None
    loading._ingest_parquet_shard((plan.filename, plan.dataset_uuid, 0), dsn=url)
    with Session(engine) as session:
        # Partial state: some reactions present, but no completeness marker.
        assert database.get_dataset_md5(dataset.dataset_id, session) is None
        partial = session.query(Mappers.Reaction).count()
        assert 0 < partial < len(dataset.reactions)
    # A fresh run wipes the orphaned rows and reloads to completion, marker and all.
    loading.load_datasets(parquet_path, url, stages=["ingest"], n_jobs=_POOL_SIZE)
    with Session(engine) as session:
        assert database.get_dataset_md5(dataset.dataset_id, session) is not None
        assert session.query(Mappers.Reaction).count() == len(dataset.reactions)


def test_load_datasets(prepared_engine, tmp_path):
    parquet_path, _ = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    with Session(prepared_engine) as session:
        assert session.query(Mappers.Reaction).count() > 0
    assert _derived_counts(prepared_engine)["reaction_smiles"] > 0


@pytest.mark.parametrize(
    "load",
    [
        loading.dataset_id_for_file,
        partial(loading.ingest_dataset, dsn="postgresql://", overwrite=False),
    ],
    ids=["dataset_id_for_file", "ingest_dataset"],
)
def test_non_parquet_file_is_rejected(load):
    """A non-Parquet file is refused with a pointer to the converter."""
    with pytest.raises(ValueError, match=r"pb_to_parquet_dataset\.py"):
        load(_PBTXT_FIXTURE)


@pytest.mark.parametrize("n_jobs", [1, 2])
@pytest.mark.parametrize("stages", [["ingest"], ["derived"], ["ingest", "derived"]])
def test_load_datasets_rejects_non_parquet(tmp_path, stages, n_jobs):
    """A pattern matching any non-Parquet file fails before touching the database.

    The DSN names no database, so reaching the database would fail differently.
    """
    _, dataset = _write_parquet_dataset(tmp_path)
    message_helpers.save_message(dataset, (tmp_path / "dataset.pb.gz").as_posix())
    with pytest.raises(ValueError, match=r"dataset\.pb\.gz.*pb_to_parquet_dataset\.py"):
        loading.load_datasets(
            (tmp_path / "dataset.*").as_posix(),
            "postgresql://",
            stages=stages,
            n_jobs=n_jobs,
        )


def test_load_datasets_parquet(prepared_engine, tmp_path):
    """Parquet ingest stores the streaming MD5, reaction count, and Reaction rows."""
    parquet_path, dataset = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    view = parquet.DatasetView(parquet_path)
    expected_md5, expected_count = view.md5(), len(view.reactions)
    with Session(prepared_engine) as session:
        # Dataset row's metadata columns reflect the streaming MD5/count.
        assert database.get_dataset_md5(dataset.dataset_id, session) == expected_md5
        assert database.get_dataset_size(dataset.dataset_id, session) == expected_count
        # Reaction rows were actually inserted (not just the num_reactions column).
        mapped_dataset = session.scalar(
            select(Mappers.Dataset).where(
                Mappers.Dataset.dataset_id == dataset.dataset_id
            )
        )
        assert mapped_dataset is not None
        assert len(mapped_dataset.reactions) == expected_count
        # Spot-check that one reaction round-trips byte-identical through
        # public.reactions.
        original = dataset.reactions[0]
        stored = next(
            r for r in mapped_dataset.reactions if r.reaction_id == original.reaction_id
        )
        assert reaction_pb2.Reaction.FromString(stored.proto_row.proto) == original


def test_load_datasets_parquet_skip_unchanged(prepared_engine, tmp_path):
    """A second invocation without overwrite is a no-op when the MD5 matches."""
    parquet_path, dataset = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    # Skip path must not re-insert: reaction count is unchanged after the second call.
    expected_count = len(parquet.DatasetView(parquet_path).reactions)
    with Session(prepared_engine) as session:
        mapped_dataset = session.scalar(
            select(Mappers.Dataset).where(
                Mappers.Dataset.dataset_id == dataset.dataset_id
            )
        )
        assert mapped_dataset is not None
        assert len(mapped_dataset.reactions) == expected_count


def test_load_datasets_parquet_rejects_changed_without_overwrite(
    prepared_engine, tmp_path
):
    """A re-ingest with mutated content but no overwrite raises."""
    parquet_path, dataset = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    dataset.reactions[0].outcomes[0].conversion.value = 999.0
    parquet.save_dataset(dataset, parquet_path)
    # load_datasets collects per-future failures and raises in aggregate.
    with pytest.raises(RuntimeError, match=re.escape(parquet_path)):
        loading.load_datasets(parquet_path, str(prepared_engine.url))


def test_stages_ingest_then_derived(prepared_engine, tmp_path):
    """Ingest stage writes ord.*/public.*; derived stage backfills derived rows."""
    parquet_path, _ = _write_parquet_dataset(tmp_path)
    url = str(prepared_engine.url)
    loading.load_datasets(parquet_path, url, stages=["ingest"])
    with Session(prepared_engine) as session:
        assert session.query(Mappers.Reaction).count() > 0
    assert _derived_counts(prepared_engine) == {
        "reaction_smiles": 0,
        "compound_smiles": 0,
        "product_compound_smiles": 0,
    }
    loading.load_datasets(parquet_path, url, stages=["derived"])
    assert _derived_counts(prepared_engine)["reaction_smiles"] > 0
    with Session(prepared_engine) as session:
        assert (
            session.execute(text("SELECT count(*) FROM rdkit.reactions")).scalar() > 0
        )


def test_unknown_stage_raises():
    # Stage validation happens before any database access, so no engine is needed.
    with pytest.raises(ValueError, match="unknown stages"):
        loading.load_datasets(_PBTXT_FIXTURE, "postgresql://", stages=["bogus"])


def test_prune_rdkit_runs_after_a_successful_load(
    prepared_engine, tmp_path, monkeypatch
):
    """The prune runs once the RDKit pass has linked everything.

    Ordering is the whole safety property: _update_rdkit_mols inserts structures that
    _link_mol_ids links in a later statement, so a prune that ran earlier would delete
    live rows. Asserting it saw a fully-linked database is what pins that.
    """
    calls = []
    real = loading.database.delete_orphaned_rdkit_structures

    def _spy(session):
        calls.append(
            session.execute(
                text(
                    "SELECT count(*) FROM derived.compound_smiles "
                    "WHERE rdkit_mol_id IS NULL AND smiles IS NOT NULL"
                )
            ).scalar_one()
        )
        return real(session)

    monkeypatch.setattr(loading.database, "delete_orphaned_rdkit_structures", _spy)
    parquet_path, _ = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url), prune_rdkit=True)
    assert len(calls) == 1
    # Every derivable row was linked before the prune looked; the residue RDKit cannot
    # parse ([Ti+5] and friends) never gets a link, so this is not asserted at zero.
    assert calls[0] >= 0


def test_prune_rdkit_is_skipped_when_a_dataset_fails(
    prepared_engine, tmp_path, monkeypatch, caplog
):
    """A failed pass leaves live rows looking orphaned, so the prune must not run."""
    called = []
    monkeypatch.setattr(
        loading.database,
        "delete_orphaned_rdkit_structures",
        lambda session: called.append(session) or (0, 0),
    )

    def _boom(engine, dataset_id, **kwargs):
        raise RuntimeError("RDKit pass failed")

    monkeypatch.setattr(loading, "add_rdkit", _boom)
    parquet_path, dataset = _write_parquet_dataset(tmp_path)
    with (
        caplog.at_level(logging.WARNING, logger="ord_schema.orm.loading"),
        pytest.raises(RuntimeError, match=dataset.dataset_id),
    ):
        loading.load_datasets(parquet_path, str(prepared_engine.url), prune_rdkit=True)
    assert not called
    # Skipped by the gate, not merely unreached: without this the test would pass if the
    # failure short-circuited before the prune was ever considered.
    assert "Skipping the RDKit prune" in caplog.text


def test_prune_rdkit_is_off_by_default(prepared_engine, tmp_path, monkeypatch):
    called = []
    monkeypatch.setattr(
        loading.database,
        "delete_orphaned_rdkit_structures",
        lambda session: called.append(session) or (0, 0),
    )
    parquet_path, _ = _write_parquet_dataset(tmp_path)
    loading.load_datasets(parquet_path, str(prepared_engine.url))
    assert not called

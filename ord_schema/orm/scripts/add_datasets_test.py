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

"""Tests for ord_schema.orm.scripts.add_datasets.

Loading behavior is covered in ord_schema.orm.loading_test; these cover the CLI wiring
(argument parsing, stage validation) and that main delegates to loading.load_datasets.
"""

import pathlib

import pytest
from sqlalchemy.orm import Session

from ord_schema import message_helpers, parquet
from ord_schema.orm.mappers import Mappers
from ord_schema.orm.scripts import add_datasets
from ord_schema.proto import dataset_pb2

_PBTXT_FIXTURE = str(
    pathlib.Path(__file__).parent / ".." / "testdata" / "ord-nielsen-example.pbtxt"
)


def test_main(prepared_engine, tmp_path):
    """main() parses args and runs both stages over the matching datasets."""
    dataset = message_helpers.load_message(_PBTXT_FIXTURE, dataset_pb2.Dataset)
    parquet_path = (tmp_path / "dataset.parquet").as_posix()
    parquet.save_dataset(dataset, parquet_path)
    argv = ["--dsn", str(prepared_engine.url), "--pattern", parquet_path]
    add_datasets.main(add_datasets.parse_args(argv))
    with Session(prepared_engine) as session:
        assert session.query(Mappers.Reaction).count() > 0


def test_unknown_stage_rejected():
    with pytest.raises(SystemExit, match="Unknown --stages"):
        add_datasets.main(
            add_datasets.parse_args(["--pattern", _PBTXT_FIXTURE, "--stages", "bogus"])
        )


@pytest.mark.parametrize(
    ("argv", "expected"),
    [
        ([], {"rederive": False, "prune_rdkit": False}),
        (["--rederive"], {"rederive": True, "prune_rdkit": False}),
        (["--prune_rdkit"], {"rederive": False, "prune_rdkit": True}),
        (
            ["--rederive", "--prune_rdkit"],
            {"rederive": True, "prune_rdkit": True},
        ),
    ],
)
def test_rebuild_flags_reach_load_datasets(monkeypatch, argv, expected):
    """Both rebuild flags are forwarded, and both default off.

    They are destructive, so a wiring mistake either silently does nothing or silently
    deletes; neither shows up in the loading tests, which call load_datasets directly.
    """
    captured = {}
    monkeypatch.setattr(
        add_datasets.loading,
        "load_datasets",
        lambda *args, **kwargs: captured.update(kwargs),
    )
    add_datasets.main(
        add_datasets.parse_args(["--pattern", _PBTXT_FIXTURE, "--dsn", "x", *argv])
    )
    assert {key: captured[key] for key in expected} == expected

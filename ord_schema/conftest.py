# Copyright 2026 Open Reaction Database Project Authors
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

"""Pytest fixtures shared across ord_schema tests."""

import pathlib
from collections.abc import Callable
from typing import IO, Any, Self

import pytest


class _FailsPartway:
    """A file whose first write stores half of its data and raises ``OSError``."""

    def __init__(self, file: IO[Any]) -> None:
        self._file = file

    def write(self, data: Any) -> int:
        self._file.write(data[: len(data) // 2])
        raise OSError("disk full")

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self._file.close()


@pytest.fixture
def fail_writes_partway(monkeypatch: pytest.MonkeyPatch) -> Callable[[], None]:
    """Returns a function that makes later writes through ``pathlib.Path`` fail.

    Once it is called, a file opened in a ``"w"`` mode with ``Path.open``, which
    ``Path.write_text`` also goes through, stores half of the data given to its first
    ``write`` and raises ``OSError("disk full")``. Files opened in other modes are
    unaffected.
    """
    real_open = pathlib.Path.open

    def open_then_fail(
        self: pathlib.Path, mode: str = "r", *args: Any, **kwargs: Any
    ) -> IO[Any] | _FailsPartway:
        file = real_open(self, mode, *args, **kwargs)
        return _FailsPartway(file) if "w" in mode else file

    def arm() -> None:
        monkeypatch.setattr(pathlib.Path, "open", open_then_fail)

    return arm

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
"""Tests for ord_schema.atomic_io."""

import os
import pathlib
import stat
import sys

import pytest

from ord_schema import atomic_io


def _read(path: str) -> bytes:
    with pathlib.Path(path).open("rb") as f:
        return f.read()


def _write(path: str, data: bytes) -> None:
    with pathlib.Path(path).open("wb") as f:
        f.write(data)


def _mode(path: str | os.PathLike[str]) -> int:
    return stat.S_IMODE(pathlib.Path(path).stat().st_mode)


# os.chmod on Windows sets only the read-only flag, and a file's mode reads back as
# 0o666 or 0o444, so the permission bits these tests check do not exist there.
_POSIX_MODES = pytest.mark.skipif(
    sys.platform == "win32", reason="Windows files have no permission bits"
)


# 0o000 pins the base mode, 0o022 is the common default, and 0o077 leaves only
# the owner's bits.
@pytest.fixture(params=[0o000, 0o022, 0o077], ids=lambda mask: f"umask{mask:03o}")
def umask(request):
    """Sets the process umask for one test and restores the previous one after."""
    previous = os.umask(request.param)
    yield request.param
    os.umask(previous)


def test_atomic_path_publishes_on_clean_exit(tmp_path):
    dest = (tmp_path / "out.bin").as_posix()
    with atomic_io.atomic_path(dest) as tmp:
        # The temp lives in the destination's directory with a unique random
        # suffix bracketed by the basename and ``.tmp``.
        assert pathlib.Path(tmp).parent == pathlib.Path(dest).parent
        assert tmp != dest
        assert pathlib.Path(tmp).name.startswith("out.bin.")
        assert tmp.endswith(".tmp")
        _write(tmp, b"hello")
        assert not pathlib.Path(dest).exists(), "destination must not exist before exit"
    assert _read(dest) == b"hello"
    # Only the destination remains; no orphan temp.
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == ["out.bin"]


def test_atomic_path_replaces_existing_destination(tmp_path):
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"old")
    with atomic_io.atomic_path(dest) as tmp:
        _write(tmp, b"new")
    assert _read(dest) == b"new"
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == ["out.bin"]


def test_atomic_path_removes_temp_on_exception(tmp_path):
    dest = (tmp_path / "out.bin").as_posix()
    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(RuntimeError, match="boom"), atomic_io.atomic_path(dest) as tmp:  # noqa: PT012
        _write(tmp, b"partial")
        raise RuntimeError("boom")
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == []


def test_atomic_path_preserves_destination_on_exception(tmp_path):
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"original")
    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(RuntimeError, match="boom"), atomic_io.atomic_path(dest) as tmp:  # noqa: PT012
        _write(tmp, b"partial")
        raise RuntimeError("boom")
    assert _read(dest) == b"original"
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == ["out.bin"]


def test_atomic_path_removes_temp_on_keyboard_interrupt(tmp_path):
    """KeyboardInterrupt (a BaseException) also triggers cleanup, per contract."""
    dest = (tmp_path / "out.bin").as_posix()
    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(KeyboardInterrupt), atomic_io.atomic_path(dest) as tmp:  # noqa: PT012
        _write(tmp, b"partial")
        raise KeyboardInterrupt
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == []


def test_atomic_path_swallows_missing_temp_on_exception(tmp_path):
    """Cleanup must succeed even if the temp was already removed by something else."""
    dest = (tmp_path / "out.bin").as_posix()
    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(RuntimeError, match="boom"), atomic_io.atomic_path(dest) as tmp:  # noqa: PT012
        pathlib.Path(tmp).unlink()  # Remove the temp out from under us.
        raise RuntimeError("boom")
    assert sorted(q.name for q in pathlib.Path(tmp_path).iterdir()) == []


def test_atomic_path_raises_the_original_error_when_the_temp_cannot_be_removed(
    tmp_path, monkeypatch
):
    """A temp that cannot be removed, as Windows refuses for an open file, stays put."""
    dest = (tmp_path / "out.bin").as_posix()

    def refuse_unlink(self, missing_ok=False):
        raise PermissionError("in use")

    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(RuntimeError, match="boom"), atomic_io.atomic_path(dest) as tmp:  # noqa: PT012
        _write(tmp, b"partial")
        monkeypatch.setattr(pathlib.Path, "unlink", refuse_unlink)
        raise RuntimeError("boom")
    assert not pathlib.Path(dest).exists()


def test_atomic_path_unique_temps_for_concurrent_callers(tmp_path):
    """Overlapping atomic_path contexts on the same destination get distinct temps."""
    dest = (tmp_path / "out.bin").as_posix()
    with atomic_io.atomic_path(dest) as tmp1, atomic_io.atomic_path(dest) as tmp2:
        assert tmp1 != tmp2


@_POSIX_MODES
def test_atomic_path_gives_a_new_file_the_mode_open_would(tmp_path, umask):
    """The published file gets 0o666 masked by the umask, like open(path, "w")."""
    reference = tmp_path / "reference.bin"
    _write(reference.as_posix(), b"")
    dest = (tmp_path / "out.bin").as_posix()
    with atomic_io.atomic_path(dest) as tmp:
        assert _mode(tmp) == 0o600
        _write(tmp, b"hello")
    assert _mode(dest) == _mode(reference) == 0o666 & ~umask


@_POSIX_MODES
def test_atomic_path_keeps_an_existing_destinations_permissions(tmp_path, umask):
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"old")
    pathlib.Path(dest).chmod(0o604)
    with atomic_io.atomic_path(dest) as tmp:
        _write(tmp, b"new")
    assert _read(dest) == b"new"
    assert _mode(dest) == 0o604


@_POSIX_MODES
def test_atomic_path_keeps_a_private_files_new_contents_private(tmp_path, umask):
    """A 0o600 file's replacement is never readable by others, whatever the umask."""
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"old secret")
    pathlib.Path(dest).chmod(0o600)
    with atomic_io.atomic_path(dest) as tmp:
        assert _mode(tmp) == 0o600
        _write(tmp, b"new secret")
        assert _mode(tmp) == 0o600
    assert _read(dest) == b"new secret"
    assert _mode(dest) == 0o600


@_POSIX_MODES
def test_atomic_path_does_not_carry_setuid_onto_new_content(tmp_path):
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"old")
    pathlib.Path(dest).chmod(0o4750)
    with atomic_io.atomic_path(dest) as tmp:
        _write(tmp, b"new")
    assert _mode(dest) == 0o750


@_POSIX_MODES
def test_atomic_path_keeps_permissions_when_the_writer_replaces_the_temp(tmp_path):
    """Permissions are copied at publish, after a writer that recreated the temp."""
    dest = (tmp_path / "out.bin").as_posix()
    _write(dest, b"old")
    pathlib.Path(dest).chmod(0o640)
    with atomic_io.atomic_path(dest) as tmp:
        pathlib.Path(tmp).unlink()
        _write(tmp, b"new")
        pathlib.Path(tmp).chmod(0o600)
    assert _read(dest) == b"new"
    assert _mode(dest) == 0o640


def test_atomic_path_writes_through_a_symlinked_destination(tmp_path):
    """Like open(path, "w"): the target is replaced, and the link stays a link."""
    (tmp_path / "real").mkdir()
    target = tmp_path / "real" / "out.bin"
    _write(target.as_posix(), b"old")
    link = tmp_path / "link.bin"
    link.symlink_to(pathlib.Path("real") / "out.bin")
    with atomic_io.atomic_path(link) as tmp:
        # The temp sits beside the target, so the rename stays in one directory.
        assert pathlib.Path(tmp).parent == target.parent
        _write(tmp, b"new")
    assert link.is_symlink()
    assert link.readlink() == pathlib.Path("real") / "out.bin"
    assert _read(target.as_posix()) == b"new"
    assert sorted(q.name for q in tmp_path.iterdir()) == ["link.bin", "real"]
    assert sorted(q.name for q in target.parent.iterdir()) == ["out.bin"]


@_POSIX_MODES
def test_atomic_path_keeps_a_symlinked_targets_permissions(tmp_path):
    (tmp_path / "real").mkdir()
    target = tmp_path / "real" / "out.bin"
    _write(target.as_posix(), b"old")
    target.chmod(0o640)
    link = tmp_path / "link.bin"
    link.symlink_to(pathlib.Path("real") / "out.bin")
    with atomic_io.atomic_path(link) as tmp:
        _write(tmp, b"new")
    assert _mode(target) == 0o640


def test_atomic_path_creates_the_target_of_a_dangling_symlink(tmp_path):
    (tmp_path / "real").mkdir()
    target = tmp_path / "real" / "out.bin"
    link = tmp_path / "link.bin"
    link.symlink_to(target)
    with atomic_io.atomic_path(link) as tmp:
        _write(tmp, b"new")
    assert link.is_symlink()
    assert _read(target.as_posix()) == b"new"


@_POSIX_MODES
def test_atomic_path_gives_a_dangling_symlinks_target_the_mode_open_would(
    tmp_path, umask
):
    (tmp_path / "real").mkdir()
    target = tmp_path / "real" / "out.bin"
    link = tmp_path / "link.bin"
    link.symlink_to(target)
    with atomic_io.atomic_path(link) as tmp:
        _write(tmp, b"new")
    assert _mode(target) == 0o666 & ~umask


def test_atomic_path_leaves_a_symlinked_destination_alone_on_exception(tmp_path):
    (tmp_path / "real").mkdir()
    target = tmp_path / "real" / "out.bin"
    _write(target.as_posix(), b"original")
    link = tmp_path / "link.bin"
    link.symlink_to(target)
    # (abort-on-exception test: the multi-statement body in the context is under test)
    with pytest.raises(RuntimeError, match="boom"), atomic_io.atomic_path(link) as tmp:  # noqa: PT012
        _write(tmp, b"partial")
        raise RuntimeError("boom")
    assert link.is_symlink()
    assert _read(target.as_posix()) == b"original"
    assert sorted(q.name for q in target.parent.iterdir()) == ["out.bin"]


def test_atomic_path_removes_temp_when_the_rename_fails(tmp_path):
    dest = tmp_path / "out.bin"
    dest.mkdir()
    # POSIX refuses the rename with IsADirectoryError, Windows with PermissionError.
    with (
        pytest.raises(OSError, match=r"Is a directory|Access is denied"),
        atomic_io.atomic_path(dest) as tmp,
    ):
        _write(tmp, b"new")
    assert dest.is_dir()
    assert sorted(q.name for q in tmp_path.iterdir()) == ["out.bin"]


def test_create_temp_skips_a_taken_name(tmp_path, monkeypatch):
    """A name another writer already holds is left alone and a fresh one is drawn."""
    names = iter(["taken", "fresh"])
    monkeypatch.setattr(atomic_io.secrets, "token_hex", lambda nbytes: next(names))
    taken = tmp_path / "out.bin.taken.tmp"
    _write(taken.as_posix(), b"another writer")
    temp, destination = atomic_io.create_temp(tmp_path / "out.bin")
    assert temp == os.fspath(tmp_path / "out.bin.fresh.tmp")
    assert destination == os.fspath(tmp_path / "out.bin")
    assert _read(temp) == b""
    assert _read(taken.as_posix()) == b"another writer"


def test_create_temp_gives_up_when_every_name_is_taken(tmp_path, monkeypatch):
    calls = []

    def token_hex(nbytes):
        calls.append(nbytes)
        return "taken"

    monkeypatch.setattr(atomic_io.secrets, "token_hex", token_hex)
    _write((tmp_path / "out.bin.taken.tmp").as_posix(), b"")
    with pytest.raises(FileExistsError, match="No unused temporary file name"):
        atomic_io.create_temp(tmp_path / "out.bin")
    assert len(calls) == atomic_io._MAX_TEMP_ATTEMPTS


def test_create_temp_returns_absolute_paths(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    temp, destination = atomic_io.create_temp("out.bin")
    assert pathlib.Path(temp).is_absolute()
    assert pathlib.Path(temp).parent == tmp_path
    assert destination == os.fspath(tmp_path / "out.bin")

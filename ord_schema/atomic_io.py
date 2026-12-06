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
"""Atomic-write helpers.

Centralizes the write-to-tmp-then-rename pattern used throughout ``ord_schema`` so
partial files never appear at a destination path on crash, exception, or interrupt.
The temp is private while it is written, and the published file ends up as
``open(path, "w")`` would leave it: a new file gets the umask-default mode, an
existing one keeps its permission bits, and a symlinked ``path`` is written through
to its target. On Windows, where ``os.chmod`` sets only the read-only flag, that flag
is the one permission that applies, and the temp is not private.
"""

import contextlib
import errno
import os
import pathlib
import secrets
from collections.abc import Iterator

# Random names carry 64 bits, so needing more than one attempt already means
# something else is creating files under the same names.
_MAX_TEMP_ATTEMPTS = 100


def _open_sibling(destination: pathlib.Path, mode: int) -> tuple[int, pathlib.Path]:
    """Creates and opens an unused ``<basename>.<random hex>.tmp`` beside a file.

    Args:
        destination: The resolved destination whose directory and name it takes.
        mode: The mode passed to ``os.open``, which the kernel masks with the umask.

    Returns:
        The new file's write-only descriptor, which the caller closes, and its path.

    Raises:
        FileExistsError: If no unused name turns up in ``_MAX_TEMP_ATTEMPTS`` tries.
    """
    for _ in range(_MAX_TEMP_ATTEMPTS):
        path = destination.parent / f"{destination.name}.{secrets.token_hex(8)}.tmp"
        try:
            return os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, mode), path
        except FileExistsError:
            continue
    raise FileExistsError(
        errno.EEXIST, "No unused temporary file name", os.fspath(destination)
    )


def create_temp(path: str | os.PathLike[str]) -> tuple[str, str]:
    """Creates an empty temp file to publish onto ``path`` with ``publish_temp``.

    ``path`` is resolved through any symlinks first, so the publish replaces a
    symlinked destination's target, as ``open(path, "w")`` writes through to it,
    and leaves the link in place. The temp sits in the resolved destination's
    directory, so the rename stays on one filesystem, and is named
    ``<basename>.<random hex>.tmp``, so concurrent writers get distinct temps.

    The temp is created with mode 0o600, so no other user can open it while it
    is written, and ``publish_temp`` sets the final mode just before the rename.
    A looser mode while writing would let a reader who opened the temp keep
    reading through that handle after the chmod, exposing the new contents of a
    private file. This holds while the caller writes the temp in place; a writer
    that replaces it with a file of its own, as DuckDB's ``COPY`` does, gives
    that file its own mode until the publish.

    Args:
        path: The destination to publish to; may be relative or a symlink.

    Returns:
        The temp's path and the resolved destination, both absolute.

    Raises:
        FileExistsError: If no unused name turns up in ``_MAX_TEMP_ATTEMPTS`` tries.
    """
    destination = pathlib.Path(path).resolve()
    fd, temp = _open_sibling(destination, 0o600)
    os.close(fd)
    return os.fspath(temp), os.fspath(destination)


def _new_file_mode(destination: pathlib.Path) -> int:
    """Returns the permission bits ``open(destination, "w")`` would give a new file.

    An empty probe file is created beside ``destination`` with mode 0o666, which
    the kernel masks with the umask, and removed again. Reading the umask itself
    means setting it, which is not thread-safe.

    Args:
        destination: The resolved destination, which does not exist.

    Returns:
        The probe's 0o777 permission bits.
    """
    fd, probe = _open_sibling(destination, 0o666)
    try:
        return os.fstat(fd).st_mode & 0o777
    finally:
        os.close(fd)
        probe.unlink()


def publish_temp(temp: str, destination: str) -> None:
    """Gives ``temp`` its final permissions and renames it onto ``destination``.

    The permissions are what ``open(destination, "w")`` would leave: an existing
    destination's, or for a new file 0o666 masked by the umask. They are set just
    before the rename, after the caller has finished writing, so they hold even
    for a writer that replaced the temp with a file of its own. Only the 0o777
    bits are copied from an existing file, never setuid, setgid, or sticky, so a
    rewrite cannot carry privilege bits onto new content.

    Args:
        temp: The temp path ``create_temp`` returned.
        destination: The destination ``create_temp`` returned.
    """
    destination_path = pathlib.Path(destination)
    try:
        mode = destination_path.stat().st_mode & 0o777
    except FileNotFoundError:
        mode = _new_file_mode(destination_path)
    pathlib.Path(temp).chmod(mode)
    pathlib.Path(temp).replace(destination)


@contextlib.contextmanager
def atomic_path(path: str | os.PathLike[str]) -> Iterator[str]:
    """Yields a temp path to write; publishes it onto ``path`` on clean exit.

    Usage:
        with atomic_path(dest) as tmp, open(tmp, "wb") as f:
            f.write(...)

    The temp comes from ``create_temp`` and is created empty on entry; callers
    typically open it for writing and overwrite it. On clean exit
    ``publish_temp`` renames it onto ``path`` (or onto the target of a symlinked
    ``path``) via ``os.replace``, which is atomic on POSIX because the temp is in
    the same directory. On any exception (including ``KeyboardInterrupt``), and
    if the rename itself fails, the temp is removed best-effort and the original
    ``path`` is left untouched.

    Args:
        path: The destination to publish to.

    Yields:
        The temp's absolute path.
    """
    tmp, destination = create_temp(path)
    try:
        yield tmp
        publish_temp(tmp, destination)
    except BaseException:
        # Any OSError, so the error being unwound is the one that propagates: Windows
        # refuses to remove a file that is still open.
        with contextlib.suppress(OSError):
            pathlib.Path(tmp).unlink()
        raise

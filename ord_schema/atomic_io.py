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
The published file ends up as ``open(path, "w")`` would leave it: a new file gets
the umask-default mode, an existing one keeps its permission bits, and a symlinked
``path`` is written through to its target.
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


def create_temp(path: str | os.PathLike[str]) -> tuple[str, str]:
    """Creates an empty temp file to publish onto ``path`` with ``publish_temp``.

    ``path`` is resolved through any symlinks first, so the publish replaces a
    symlinked destination's target, as ``open(path, "w")`` writes through to it,
    and leaves the link in place. The temp sits in the resolved destination's
    directory, so the rename stays on one filesystem, and is named
    ``<basename>.<random hex>.tmp``, so concurrent writers get distinct temps.

    The temp is created by ``os.open`` with mode 0o666, which the kernel masks
    with the process umask: the mode ``open(path, "w")`` gives a new file.
    ``tempfile.mkstemp`` would make it 0o600 whatever the umask, and reading the
    umask means setting it, which is not thread-safe.

    Args:
        path: The destination to publish to; may be relative or a symlink.

    Returns:
        The temp's path and the resolved destination, both absolute.

    Raises:
        FileExistsError: If no unused name turns up in ``_MAX_TEMP_ATTEMPTS`` tries.
    """
    destination = pathlib.Path(path).resolve()
    for _ in range(_MAX_TEMP_ATTEMPTS):
        temp = destination.parent / f"{destination.name}.{secrets.token_hex(8)}.tmp"
        try:
            fd = os.open(temp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
        except FileExistsError:
            continue
        os.close(fd)
        return os.fspath(temp), os.fspath(destination)
    raise FileExistsError(
        errno.EEXIST, "No unused temporary file name", os.fspath(destination)
    )


def publish_temp(temp: str, destination: str) -> None:
    """Renames ``temp`` onto ``destination``, keeping an existing file's permissions.

    An existing ``destination``'s permission bits are copied onto ``temp`` just
    before the rename, after the caller has finished writing, so they hold even
    for a writer that replaced the temp with a file of its own. Only the 0o777
    bits are copied, never setuid, setgid, or sticky, so a rewrite cannot carry
    privilege bits onto new content.

    Args:
        temp: The temp path ``create_temp`` returned.
        destination: The destination ``create_temp`` returned.
    """
    try:
        mode = pathlib.Path(destination).stat().st_mode
    except FileNotFoundError:
        pass
    else:
        pathlib.Path(temp).chmod(mode & 0o777)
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
        with contextlib.suppress(FileNotFoundError):
            pathlib.Path(tmp).unlink()
        raise

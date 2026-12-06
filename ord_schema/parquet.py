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
"""Parquet-based serialization for Dataset messages.

Each Parquet file is a serialized ``Dataset``:

* Rows are ``Reaction`` messages with columns ``reaction_id`` (string) and
  ``reaction`` (serialized wire-format bytes).
* The ``Dataset`` scalar fields (``dataset_id``, ``name``, ``description``)
  are stored in the Parquet footer key-value metadata under ``ord.*`` keys.
* ``Dataset.reaction_ids`` is not persisted — the ``reaction_id`` column is
  the source of truth.

This layout supports random access (by row group) and streaming iteration
without loading the full dataset into memory.
"""

import bisect
import contextlib
import hashlib
import itertools
import operator
import os
import pathlib
from collections.abc import Iterable, Iterator
from types import TracebackType
from typing import Self, overload

import pyarrow as pa
import pyarrow.parquet as pq

from ord_schema import atomic_io
from ord_schema.proto import dataset_pb2, reaction_pb2

SCHEMA_VERSION = "1"

_META_PREFIX = "ord."
_META_SCHEMA_VERSION = _META_PREFIX + "schema_version"
_META_DATASET_ID = _META_PREFIX + "dataset_id"
_META_NAME = _META_PREFIX + "name"
_META_DESCRIPTION = _META_PREFIX + "description"

_SCHEMA = pa.schema(
    [
        pa.field("reaction_id", pa.string(), nullable=False),
        pa.field("reaction", pa.binary(), nullable=False),
    ]
)


class DatasetWriter:
    """Streaming writer for a Parquet dataset.

    Reactions are buffered and flushed to a new row group every
    ``row_group_size`` rows, so peak memory stays bounded regardless of the
    total number of reactions written.

    ``name`` and ``description`` are required; ``dataset_id`` is optional
    because it is assigned during the submission process. Zero reactions is
    permitted: a streaming writer only learns the count at ``close``, where
    failing would be too late to help. ``save_dataset`` has the whole message
    and rejects an empty one up front.

    Example:
        with DatasetWriter(path, name="big dataset", description="...") as writer:
            for reaction in source:
                writer.write(reaction)
    """

    def __init__(
        self,
        path: str | os.PathLike[str],
        *,
        name: str,
        description: str,
        dataset_id: str | None = None,
        compression: str = "zstd",
        row_group_size: int = 1000,
    ) -> None:
        """Opens a Parquet writer that publishes atomically to ``path`` on close.

        Args:
            path: Destination path for the published Parquet file.
            name: Dataset name; must be non-empty.
            description: Dataset description; must be non-empty.
            dataset_id: Optional dataset ID, assigned during submission.
            compression: Parquet compression codec.
            row_group_size: Number of reactions buffered per row group.

        Raises:
            ValueError: If ``name`` or ``description`` is empty.
        """
        if not name:
            raise ValueError("DatasetWriter requires a non-empty name")
        if not description:
            raise ValueError("DatasetWriter requires a non-empty description")
        self._row_group_size = row_group_size
        self._schema = _build_schema(
            name=name, description=description, dataset_id=dataset_id
        )
        # Atomic publish: write to a temp beside the destination, publish it
        # onto `path` on successful close, remove it on exception. Same
        # semantics as ``atomic_io.atomic_path``, inlined because the
        # open/close lifecycle is split across __init__/close().
        self._tmp_path, self._path = atomic_io.create_temp(path)
        try:
            self._writer = pq.ParquetWriter(
                self._tmp_path, self._schema, compression=compression
            )
        except BaseException:
            with contextlib.suppress(FileNotFoundError):
                pathlib.Path(self._tmp_path).unlink()
            raise
        self._buffer_ids: list[str] = []
        self._buffer_blobs: list[bytes] = []
        self._closed = False

    def write(self, reaction: reaction_pb2.Reaction) -> None:
        """Buffers a Reaction; flushes a row group when the buffer is full.

        Args:
            reaction: Reaction to append. Serialized immediately, so later
                mutation of the message does not affect what is written.
        """
        self._buffer_ids.append(reaction.reaction_id)
        self._buffer_blobs.append(reaction.SerializeToString(deterministic=True))
        if len(self._buffer_ids) >= self._row_group_size:
            self._flush()

    def write_all(self, reactions: Iterable[reaction_pb2.Reaction]) -> None:
        """Writes an iterable of Reactions.

        Args:
            reactions: Reactions to append, in order.
        """
        for reaction in reactions:
            self.write(reaction)

    def close(self) -> None:
        """Flushes the final row group, closes the writer, and publishes the file.

        On success ``atomic_io.publish_temp`` renames the temp file onto the
        destination via ``os.replace``. On any exception during flush, close,
        or the rename (including ``KeyboardInterrupt``) the temp is removed
        best-effort and the destination is left untouched; the original error
        propagates and any secondary close error is suppressed. Idempotent
        thereafter.
        """
        if self._closed:
            return
        self._closed = True
        try:
            self._flush()
            self._writer.close()
            atomic_io.publish_temp(self._tmp_path, self._path)
        except BaseException:
            self._abort()
            raise

    def _abort(self) -> None:
        """Closes the writer and removes the temp file; the destination is untouched."""
        # try/finally so the unlink still runs if writer.close raises a
        # BaseException (e.g., KeyboardInterrupt mid-close). The original
        # error is preserved through Python's exception chaining.
        try:
            with contextlib.suppress(Exception):
                self._writer.close()
        finally:
            # Any OSError, so the error being unwound is the one that propagates:
            # Windows refuses to remove a file that is still open, which it is when
            # writer.close failed above.
            with contextlib.suppress(OSError):
                pathlib.Path(self._tmp_path).unlink()

    def _flush(self) -> None:
        """Writes the buffered Reactions as one row group, if any are pending."""
        if not self._buffer_ids:
            return
        table = pa.table(
            {"reaction_id": self._buffer_ids, "reaction": self._buffer_blobs},
            schema=self._schema,
        )
        self._writer.write_table(table, row_group_size=self._row_group_size)
        self._buffer_ids.clear()
        self._buffer_blobs.clear()

    def __enter__(self) -> Self:
        """Enters the context manager.

        Returns:
            This writer.
        """
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        """Closes the writer on success or aborts the write on exception.

        Args:
            exc_type: Exception class raised in the ``with`` body, or None.
            exc_val: Exception raised in the ``with`` body, or None.
            exc_tb: Traceback of that exception, or None.
        """
        # On exception in the with body, abort the write so the destination
        # path is never created; let the original exception propagate.
        if exc_type is None:
            self.close()
        elif not self._closed:
            self._closed = True
            self._abort()


def save_dataset(
    dataset: dataset_pb2.Dataset,
    path: str | os.PathLike[str],
    *,
    compression: str = "zstd",
    row_group_size: int = 1000,
) -> None:
    """Writes a Dataset as a Parquet file.

    ``Dataset.reaction_ids`` is not persisted; the ``reaction_id`` column
    derived from ``Dataset.reactions`` is the source of truth.

    Args:
        dataset: Dataset message. Must have at least one Reaction.
        path: Output filename.
        compression: Parquet column compression codec.
        row_group_size: Maximum number of rows per row group. Smaller groups
            give finer-grained random access; larger groups compress better.

    Raises:
        ValueError: If ``dataset.reactions`` is empty or required scalar
            fields (``name``, ``description``) are unset.
    """
    if not dataset.reactions:
        raise ValueError(
            "Dataset has no reactions; Parquet datasets require at least one Reaction."
        )
    with DatasetWriter(
        path,
        name=dataset.name,
        description=dataset.description,
        dataset_id=dataset.dataset_id or None,
        compression=compression,
        row_group_size=row_group_size,
    ) as writer:
        writer.write_all(dataset.reactions)


class _RowGroupReader:
    """Row-group reads for one Parquet file, with a one-entry cache.

    Shared by ``DatasetView.iter_reactions(row_group=...)`` and by positional access
    through ``DatasetView.reactions``, so streaming a row group and indexing into one
    resolve and cache it the same way.
    """

    def __init__(self, path: str, num_reactions: int) -> None:
        """Prepares row-group reads against a Parquet file.

        Args:
            path: Path to the backing Parquet file.
            num_reactions: Row count taken from the file footer.
        """
        self._path = path
        self._num_reactions = num_reactions
        # Deferred to the first positional read: building the index costs a second
        # footer read and one RowGroupMetaData per row group, neither of which a
        # caller that only iterates ever needs.
        self._row_group_starts: list[int] | None = None
        # Row group index paired with its table, so the two cannot desynchronize.
        self._cache: tuple[int, pa.Table] | None = None

    def read(self, row_group: int) -> pa.Table:
        """Reads one row group, caching the most recent read.

        Args:
            row_group: Row group index.

        Returns:
            A Table holding the ``reaction_id`` and ``reaction`` columns.

        Raises:
            RuntimeError: If the file no longer has that row group, meaning it was
                replaced since the view was opened.
        """
        cached = self._cache
        if cached is not None and cached[0] == row_group:
            return cached[1]
        with pq.ParquetFile(self._path) as parquet_file:
            # The caller bounds-checked against the footer read when the view was
            # opened; re-check against the file in hand so a replaced file reports
            # itself instead of surfacing as a pyarrow index error.
            if not 0 <= row_group < parquet_file.num_row_groups:
                raise RuntimeError(
                    f"{self._path} has no row group {row_group} "
                    f"({parquet_file.num_row_groups} present); the file changed "
                    "since this view was opened. Re-open the DatasetView."
                )
            table = parquet_file.read_row_group(
                row_group, columns=["reaction_id", "reaction"]
            )
        self._cache = (row_group, table)
        return table

    def reaction_at(self, position: int) -> reaction_pb2.Reaction:
        """Reads the Reaction at an absolute row position.

        Args:
            position: Row position; callers bounds-check against the row count.

        Returns:
            A freshly deserialized Reaction, not a live sub-message of a Dataset.

        Raises:
            RuntimeError: If the file's row count disagrees with the count read when
                the view was opened, meaning the file was replaced.
        """
        row_group, offset = self._locate(position)
        blob = self.read(row_group).column("reaction")[offset].as_py()
        return reaction_pb2.Reaction.FromString(blob)

    def _locate(self, position: int) -> tuple[int, int]:
        """Maps an absolute row position onto the row group holding it.

        Args:
            position: Row position, already bounds-checked against the row count.

        Returns:
            ``(row_group, offset_within_row_group)``.

        Raises:
            RuntimeError: If the file was replaced since the view was opened.
        """
        if self._row_group_starts is None:
            with pq.ParquetFile(self._path) as parquet_file:
                metadata = parquet_file.metadata
                counts = [
                    metadata.row_group(i).num_rows
                    for i in range(metadata.num_row_groups)
                ]
            # The row count was read from the footer when the view was opened, so a
            # disagreement means the file was replaced underneath it -- which
            # DatasetWriter does by design, publishing via rename onto the path.
            # Refuse rather than serve rows resolved against the wrong layout.
            if sum(counts) != self._num_reactions:
                raise RuntimeError(
                    f"{self._path} changed since this view was opened: the footer now "
                    f"reports {sum(counts)} reactions, the view was opened on "
                    f"{self._num_reactions}. Re-open the DatasetView."
                )
            # Exclusive prefix sum: element i is the absolute position of row group i's
            # first row. Sizes come from the footer because row groups are not
            # guaranteed uniform; bisect_right lands past any empty groups, which
            # share a start position with the group that follows them.
            self._row_group_starts = list(itertools.accumulate(counts, initial=0))[:-1]
        row_group = bisect.bisect_right(self._row_group_starts, position) - 1
        return row_group, position - self._row_group_starts[row_group]


class _ReactionStream:
    """List-like facade over the Reactions in a ``DatasetView``.

    Owns no file state: iteration delegates to the view's ``iter_reactions`` and
    indexing to the shared ``_RowGroupReader``, so this adds list semantics without a
    second way to read the file. ``__len__`` and ``__bool__`` come from the footer row
    count, so emptiness checks (e.g., ``if not dataset.reactions``) behave like a list
    instead of always being truthy the way a bare generator would be.
    """

    def __init__(
        self, view: "DatasetView", reader: _RowGroupReader, num_reactions: int
    ) -> None:
        """Wraps a view as a re-iterable, indexable sequence of Reactions.

        Args:
            view: View owning this stream; supplies the no-argument
                ``iter_reactions`` that ``__iter__`` delegates to.
            reader: Shared row-group reader backing positional access.
            num_reactions: Row count taken from the file footer.
        """
        self._view = view
        self._reader = reader
        self._num_reactions = num_reactions

    def __iter__(self) -> Iterator[reaction_pb2.Reaction]:
        """Opens a fresh read over the backing file.

        Yields:
            Each Reaction, in file order.
        """
        for _, reaction in self._view.iter_reactions():
            yield reaction

    def __len__(self) -> int:
        """Reports the dataset size without reading any column data.

        Returns:
            The number of Reactions, taken from the file footer.
        """
        return self._num_reactions

    def __bool__(self) -> bool:
        """Reports emptiness the way a list does, not the way a generator does.

        Returns:
            Whether the dataset holds any Reactions.
        """
        return self._num_reactions > 0

    @overload
    def __getitem__(self, key: int) -> reaction_pb2.Reaction: ...

    @overload
    def __getitem__(self, key: slice) -> list[reaction_pb2.Reaction]: ...

    def __getitem__(
        self, key: int | slice
    ) -> reaction_pb2.Reaction | list[reaction_pb2.Reaction]:
        """Reads Reactions from the backing file by position.

        A cache miss costs a footer read plus a row-group read, and the most recently
        read row group is cached, so walking indices in order pays that once per row
        group rather than once per Reaction. Iterating ``reactions`` is cheaper than
        indexing every position because it opens the file once; indexing wins when
        only a few Reactions are needed.

        Args:
            key: Index of a Reaction, negative counting from the end, or a slice.
                Slices materialize a list, matching protobuf repeated-field slicing,
                so a slice spanning the dataset costs as much memory as ``to_proto``.

        Returns:
            The Reaction at an integer ``key``, or a list of Reactions for a slice.

        Raises:
            IndexError: If an integer ``key`` is out of range.
            TypeError: If ``key`` is neither an integer nor a slice.
        """
        if isinstance(key, slice):
            return [
                self._get(index) for index in range(*key.indices(self._num_reactions))
            ]
        return self._get(operator.index(key))

    def _get(self, index: int) -> reaction_pb2.Reaction:
        """Reads a single Reaction by index.

        Args:
            index: Reaction index; negative values count from the end.

        Returns:
            The Reaction at ``index``.

        Raises:
            IndexError: If ``index`` is out of range.
        """
        position = index + self._num_reactions if index < 0 else index
        if not 0 <= position < self._num_reactions:
            raise IndexError(
                f"reaction index {index} out of range for "
                f"{self._num_reactions} reactions"
            )
        return self._reader.reaction_at(position)


class DatasetView:
    """A read-only, streaming view of a Parquet-serialized Dataset.

    Quacks like a ``dataset_pb2.Dataset`` for read-only access: ``name``,
    ``description``, and ``dataset_id`` come from the Parquet footer, and
    ``reactions`` supports iteration, length, emptiness, and indexing like a
    list while reading on demand: a fresh read per iteration, length from the
    footer, one row group per index. ``reactions`` is a read-only property so
    accidental rebinding raises; the scalars are plain writable attributes,
    which ``updates.assign_dataset_id`` relies on. The protobuf
    message methods (``SerializeToString``, ``CopyFrom``) are absent and no
    write reaches the file; ``to_proto`` materializes a real message.

    Two things differ from a real message and are worth knowing before
    substituting one for the other. Indexing returns a freshly deserialized
    Reaction rather than a live sub-message, so ``reactions[0] is
    reactions[0]`` is False and mutating the result changes nothing; and
    ``reactions`` does not compare equal to a list, so compare against
    ``list(view.reactions)`` or ``view.reactions[:]``.

    The backing file must not be replaced while a view is open: the row count
    is read once at construction, and ``DatasetWriter`` publishes by renaming
    onto its destination. Reads that can detect the mismatch raise and name
    the path; iteration reads whatever the path points at.

    ``reaction_ids`` is always empty by design: in the schema it names
    reactions stored *outside* the Dataset and is mutually exclusive with
    ``reactions``, so serving it from the ``reaction_id`` column would make
    every Parquet dataset fail validation. Use ``iter_reaction_ids`` for the
    IDs of the reactions this dataset does contain, or ``get_reaction`` to
    look one up.
    """

    def __init__(self, path: str | os.PathLike[str]) -> None:
        """Opens a read-only view backed by the Parquet file at ``path``.

        Args:
            path: Path to the Parquet-serialized Dataset.
        """
        self._path = os.fspath(path)
        with pq.ParquetFile(path) as parquet_file:
            scalars = _dataset_from_metadata(parquet_file.schema_arrow.metadata)
            num_rows = parquet_file.metadata.num_rows
            self._num_row_groups = parquet_file.num_row_groups
        self.name = scalars.name
        self.description = scalars.description
        self.dataset_id = scalars.dataset_id
        self.reaction_ids: list[str] = []
        # Built on the first get_reaction call; reading the whole reaction_id column
        # is wasted on views that only iterate or index by position.
        self._positions: dict[str, int] | None = None
        self._reader = _RowGroupReader(self._path, num_rows)
        self._reactions = _ReactionStream(self, self._reader, num_rows)

    @property
    def path(self) -> str:
        """Path to the backing Parquet file."""
        return self._path

    @property
    def num_row_groups(self) -> int:
        """Number of row groups, the unit of parallelism for ``iter_reactions``."""
        return self._num_row_groups

    @property
    def reactions(self) -> _ReactionStream:
        """Re-iterable stream of Reactions read from the backing file."""
        return self._reactions

    def iter_reactions(
        self,
        reaction_ids: Iterable[str] | None = None,
        *,
        row_group: int | None = None,
    ) -> Iterator[tuple[str, reaction_pb2.Reaction]]:
        """Streams ``(reaction_id, Reaction)`` pairs from the backing file.

        Iterating ``reactions`` is the same read with the IDs dropped; use this when
        the ID is wanted alongside the message, or to restrict the read.

        Args:
            reaction_ids: Optional iterable of reaction IDs to restrict iteration
                to. IDs not present in the file are silently skipped. Filtering
                is applied row-wise; row groups are still read in full. Pass
                ``None`` (the default) to iterate all reactions; an explicitly
                empty iterable raises ``ValueError`` since it is almost always a
                bug.
            row_group: Optional row-group index. When set, only that row group is
                read; this is the unit of parallelism for callers that fan out
                across row groups (see ``num_row_groups``).

        Yields:
            Each ``(reaction_id, Reaction)`` pair, in file order.

        Raises:
            ValueError: If ``reaction_ids`` is provided but empty.
            IndexError: If ``row_group`` is out of range.
        """
        # Arguments are checked here rather than in the generator below, so a bad
        # call fails at the call rather than at the first next().
        if reaction_ids is None:
            filter_set = None
        else:
            filter_set = set(reaction_ids)
            if not filter_set:
                raise ValueError(
                    "reaction_ids must be non-empty when provided; pass None to "
                    "iterate all"
                )
        if row_group is not None and not 0 <= row_group < self._num_row_groups:
            raise IndexError(
                f"row_group {row_group} out of range [0, {self._num_row_groups})"
            )
        return self._stream_reactions(filter_set, row_group)

    def _stream_reactions(
        self, filter_set: set[str] | None, row_group: int | None
    ) -> Iterator[tuple[str, reaction_pb2.Reaction]]:
        """Streams the file after ``iter_reactions`` has validated its arguments.

        Args:
            filter_set: Reaction IDs to keep, or None to keep all.
            row_group: Row group to restrict to, or None to read the whole file.

        Yields:
            Each ``(reaction_id, Reaction)`` pair, in file order.
        """
        if row_group is None:
            with pq.ParquetFile(self._path) as parquet_file:
                yield from _iter_reactions(parquet_file, filter_set=filter_set)
            return
        yield from _iter_table(self._reader.read(row_group), filter_set=filter_set)

    def iter_reaction_ids(self) -> Iterator[str]:
        """Streams ``reaction_id`` values without deserializing any Reaction.

        Reads only the ``reaction_id`` column, a row group at a time, so this stays
        cheap on very large files. Order matches ``iter_reactions``.

        Yields:
            Each reaction ID, in file order.
        """
        with pq.ParquetFile(self._path) as parquet_file:
            for batch in parquet_file.iter_batches(columns=["reaction_id"]):
                yield from batch.column("reaction_id").to_pylist()

    def get_reaction(self, reaction_id: str) -> reaction_pb2.Reaction:
        """Reads a single Reaction by ID.

        The first call reads the ``reaction_id`` column to build an ID-to-position
        index; later calls are a dict lookup plus one row-group read. Reading the
        whole column costs far less than deserializing the Reactions, so this beats
        a scan as soon as more than one lookup is made. Where a reaction ID appears
        more than once, the first occurrence wins.

        Args:
            reaction_id: ID of the Reaction to read.

        Returns:
            A freshly deserialized Reaction.

        Raises:
            KeyError: If ``reaction_id`` is not present in the file.
        """
        if self._positions is None:
            positions: dict[str, int] = {}
            for position, candidate in enumerate(self.iter_reaction_ids()):
                positions.setdefault(candidate, position)
            self._positions = positions
        if reaction_id not in self._positions:
            raise KeyError(reaction_id)
        return self._reader.reaction_at(self._positions[reaction_id])

    def md5(self) -> str:
        """Returns a content hash, streamed a row group at a time.

        ``dataset_md5`` returns the same hash for the ``Dataset`` message this file
        holds, and documents the scheme. The scalars come from this view, so a value
        assigned through ``updates.assign_dataset_id`` changes the hash before it
        reaches the file. The scheme is decoupled from the Parquet file layout (row
        group sizes, compression), so the same content rewritten with different
        writer settings hashes the same.

        Returns:
            The MD5 hex digest.
        """
        return _content_md5(
            name=self.name,
            description=self.description,
            dataset_id=self.dataset_id,
            reaction_ids=self.reaction_ids,
            blobs=self._iter_blobs(),
        )

    def _iter_blobs(self) -> Iterator[bytes]:
        """Streams the serialized Reaction blobs in file order, a batch at a time."""
        with pq.ParquetFile(self._path) as parquet_file:
            for batch in parquet_file.iter_batches(columns=["reaction"]):
                yield from batch.column("reaction").to_pylist()

    def to_proto(self) -> dataset_pb2.Dataset:
        """Materializes a real ``Dataset`` message, deserializing every Reaction.

        Escape hatch for the operations a view cannot serve: serialization, JSON
        conversion, mutation, and helpers that require a protobuf message. Peak
        memory scales with the whole dataset, so prefer iterating ``reactions``
        when the message itself is not required.

        Returns:
            A Dataset whose Reactions are streamed from the backing file and whose
            scalars are taken from this view, so an assignment such as
            ``updates.assign_dataset_id`` reaches the message.
        """
        dataset = dataset_pb2.Dataset(
            name=self.name, description=self.description, dataset_id=self.dataset_id
        )
        dataset.reactions.extend(self.reactions)
        return dataset


def load_dataset(path: str | os.PathLike[str]) -> dataset_pb2.Dataset:
    """Reads a full Dataset from a Parquet file.

    Every Reaction is deserialized into memory. Prefer ``DatasetView``, which reads
    the same file without materializing it, whenever a real message is not required.

    Args:
        path: Path to the Parquet-serialized Dataset.

    Returns:
        The Dataset message.
    """
    return DatasetView(path).to_proto()


def dataset_md5(dataset: dataset_pb2.Dataset) -> str:
    r"""Returns a content hash of a Dataset message, matching ``DatasetView.md5``.

    A Dataset hashes the same whether it was read from ``.pb.gz`` or from the Parquet
    file ``save_dataset`` writes for it. The hash is fed in this order:

    * ``name=<value>\n``, ``description=<value>\n``, ``dataset_id=<value>\n``
      (each omitted when unset).
    * ``reaction_id=<value>\n`` for each entry of ``reaction_ids``. Parquet does not
      persist ``reaction_ids``, so a Dataset it can hold has none and its hash is
      unaffected; a Dataset that references reactions stored elsewhere still hashes
      those references.
    * For each Reaction in order: the 8-byte big-endian length of
      ``SerializeToString(deterministic=True)``, then those bytes, which are what
      the Parquet ``reaction`` column stores. The length prefix marks the blob
      boundaries, and the reaction_id is inside the blob.

    A value holding a newline is written ``<key>#<UTF-8 byte length>=<value>\n``
    instead, so it cannot end its line early and pass for the next field.

    Args:
        dataset: Dataset message to hash.

    Returns:
        The MD5 hex digest.
    """
    return _content_md5(
        name=dataset.name,
        description=dataset.description,
        dataset_id=dataset.dataset_id,
        reaction_ids=dataset.reaction_ids,
        blobs=(
            reaction.SerializeToString(deterministic=True)
            for reaction in dataset.reactions
        ),
    )


def _content_md5(
    *,
    name: str,
    description: str,
    dataset_id: str,
    reaction_ids: Iterable[str],
    blobs: Iterable[bytes],
) -> str:
    """Returns the hash ``dataset_md5`` documents, from a Dataset's parts.

    Args:
        name: Dataset name; empty when unset.
        description: Dataset description; empty when unset.
        dataset_id: Dataset ID; empty when unset.
        reaction_ids: Entries of ``Dataset.reaction_ids``.
        blobs: Serialized Reactions, in dataset order.

    Returns:
        The MD5 hex digest.
    """
    hasher = hashlib.md5(usedforsecurity=False)
    if name:
        hasher.update(_header_line("name", name))
    if description:
        hasher.update(_header_line("description", description))
    if dataset_id:
        hasher.update(_header_line("dataset_id", dataset_id))
    for reaction_id in reaction_ids:
        hasher.update(_header_line("reaction_id", reaction_id))
    for blob in blobs:
        hasher.update(len(blob).to_bytes(8, "big"))
        hasher.update(blob)
    return hasher.hexdigest()


def _header_line(key: str, value: str) -> bytes:
    """Encodes one header line of the content hash, as ``dataset_md5`` documents.

    Args:
        key: Field name.
        value: Field value.

    Returns:
        ``key=value`` and a newline, or ``key#<length>=value`` and a newline when the
        value holds a newline of its own.
    """
    encoded = value.encode()
    if b"\n" in encoded:
        return f"{key}#{len(encoded)}=".encode() + encoded + b"\n"
    return f"{key}=".encode() + encoded + b"\n"


def _iter_reactions(
    parquet_file: pq.ParquetFile,
    *,
    filter_set: set[str] | None,
) -> Iterator[tuple[str, reaction_pb2.Reaction]]:
    """Streams an open Parquet file a batch at a time, so memory stays bounded.

    Args:
        parquet_file: Open Parquet file to read.
        filter_set: Reaction IDs to keep, or None to keep all.

    Yields:
        Each ``(reaction_id, Reaction)`` pair, in file order.
    """
    for batch in parquet_file.iter_batches(columns=["reaction_id", "reaction"]):
        yield from _iter_table(batch, filter_set=filter_set)


def _iter_table(
    table: pa.Table | pa.RecordBatch,
    *,
    filter_set: set[str] | None,
) -> Iterator[tuple[str, reaction_pb2.Reaction]]:
    """Deserializes the Reactions in one already-read table or batch.

    Args:
        table: Table or batch holding the ``reaction_id`` and ``reaction`` columns.
        filter_set: Reaction IDs to keep, or None to keep all.

    Yields:
        Each ``(reaction_id, Reaction)`` pair, in table order.
    """
    ids = table.column("reaction_id").to_pylist()
    blobs = table.column("reaction").to_pylist()
    for reaction_id, blob in zip(ids, blobs, strict=True):
        if filter_set is not None and reaction_id not in filter_set:
            continue
        yield reaction_id, reaction_pb2.Reaction.FromString(blob)


def _build_schema(*, name: str, description: str, dataset_id: str | None) -> pa.Schema:
    """Builds the Arrow schema carrying the Dataset scalars in its footer metadata.

    Args:
        name: Dataset name.
        description: Dataset description.
        dataset_id: Dataset ID, omitted from the footer when None or empty.

    Returns:
        The column schema with ``ord.*`` key-value metadata attached.
    """
    metadata = {
        _META_SCHEMA_VERSION: SCHEMA_VERSION,
        _META_NAME: name,
        _META_DESCRIPTION: description,
    }
    if dataset_id:
        metadata[_META_DATASET_ID] = dataset_id
    return _SCHEMA.with_metadata(metadata)


def _dataset_from_metadata(
    raw_metadata: dict[bytes, bytes] | None,
) -> dataset_pb2.Dataset:
    """Reads the Dataset scalars out of Parquet footer metadata.

    This is the read-side contract check for the format: an unreadable or
    unsupported footer fails here rather than surfacing as missing fields later.

    Args:
        raw_metadata: Footer key-value metadata, or None if the file has none.

    Returns:
        A Dataset with only ``name``, ``description``, and ``dataset_id`` set.

    Raises:
        ValueError: If the schema version key is missing or unsupported, or if
            ``name`` or ``description`` is missing or empty.
    """
    metadata = raw_metadata or {}

    def _get(key: str) -> str | None:
        """Returns the decoded value for ``key``, or None if absent."""
        value = metadata.get(key.encode())
        return value.decode() if value is not None else None

    version = _get(_META_SCHEMA_VERSION)
    if version is None:
        raise ValueError(
            f"missing required Parquet footer key: {_META_SCHEMA_VERSION!r}"
        )
    if version != SCHEMA_VERSION:
        raise ValueError(f"unsupported Parquet dataset schema version: {version!r}")
    name = _get(_META_NAME)
    description = _get(_META_DESCRIPTION)
    if not name:
        raise ValueError(
            f"missing or empty required Parquet footer key: {_META_NAME!r}"
        )
    if not description:
        raise ValueError(
            f"missing or empty required Parquet footer key: {_META_DESCRIPTION!r}"
        )
    dataset = dataset_pb2.Dataset(name=name, description=description)
    dataset_id = _get(_META_DATASET_ID)
    if dataset_id:
        dataset.dataset_id = dataset_id
    return dataset

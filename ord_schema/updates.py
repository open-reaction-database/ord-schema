# Copyright 2020 Open Reaction Database Project Authors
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
"""Automated updates for Reaction messages."""

import datetime
import os
import re
import uuid
from collections.abc import Iterable

from ord_schema import parquet
from ord_schema.proto import dataset_pb2, reaction_pb2

_USERNAME = "github-actions"
_EMAIL = "github-actions@github.com"

_REACTION_ID_RE = re.compile("^ord-[0-9a-f]{32}$")
_DATASET_ID_RE = re.compile("^ord_dataset-[0-9a-f]{32}$")

# reaction_id shapes the ORD Reaction Editor generates; see is_editor_placeholder_id.
_EDITOR_PLACEHOLDER_ID_RE = re.compile("^editor-[0-9a-f]{32}$")
_EDITOR_NEW_ID_RE = re.compile("^[0-9a-f]{32}$")
_EDITOR_DUPLICATE_ID_RE = re.compile("^duplicate-.*[-_][0-9a-f]{32}$")

# ``ReactionIdentifier.details`` of the CUSTOM identifier that keeps a replaced
# reaction_id as it was submitted.
SUBMITTED_REACTION_ID_DETAILS = "SUBMITTED_REACTION_ID"


def assign_dataset_id(
    dataset: dataset_pb2.Dataset | parquet.DatasetView,
) -> str:
    """Assigns a canonical ``dataset_id`` if missing or non-canonical.

    Mutates ``dataset.dataset_id`` in place. Works for both ``Dataset`` and
    ``DatasetView`` (which exposes ``dataset_id`` as a writable attribute).

    Returns:
        The (possibly newly-assigned) dataset_id.
    """
    if not _DATASET_ID_RE.fullmatch(dataset.dataset_id):
        dataset.dataset_id = f"ord_dataset-{uuid.uuid4().hex}"
    return dataset.dataset_id


def assign_id_substitutions(
    old_ids: Iterable[str],
) -> tuple[list[str | None], dict[str, str]]:
    """Pre-allocates canonical reaction IDs for a sequence of old IDs.

    A reaction's ID is replaced when the existing one is missing or does not
    match the canonical ``ord-{32 hex}`` pattern. Cross-reference rewriting
    only applies to old IDs that were non-empty (i.e., user-supplied
    placeholders); reactions whose old ID was empty get a new ID but no
    substitution entry, since nothing else could have referenced them.

    NOTE(kearnes): This does not check for the case where a Dataset is edited
    and reaction_id values are changed inappropriately. This will need to be
    either (1) caught in review or (2) found by a complex check of the diff.

    Args:
        old_ids: Reaction IDs in the order they appear in the dataset.

    Returns:
        new_ids: List parallel to ``old_ids``; entry is the new reaction_id
            to assign, or ``None`` if the old ID was already canonical.
        id_substitutions: Map of ``old_id -> new_id`` for entries where the
            old ID was a non-empty placeholder. Used to rewrite cross-references.
    """
    new_ids: list[str | None] = []
    id_substitutions: dict[str, str] = {}
    for old_id in old_ids:
        if _REACTION_ID_RE.fullmatch(old_id):
            new_ids.append(None)
            continue
        new_id = f"ord-{uuid.uuid4().hex}"
        new_ids.append(new_id)
        if old_id:
            id_substitutions[old_id] = new_id
    return new_ids, id_substitutions


def is_editor_placeholder_id(reaction_id: str) -> bool:
    """Returns True if ``reaction_id`` has the shape of an ORD Reaction Editor ID.

    The editor's placeholder is ``editor-<hex>``, where ``<hex>`` is a
    ``uuid4().hex`` (32 lowercase hex characters); it gives one to a reaction with no
    ID and to one whose ID another reaction in its dataset already has. Reactions
    saved by earlier versions of the editor carry its earlier shapes: ``uuid4().hex``
    alone for a new reaction, and ``duplicate-<id>-<hex>`` or
    ``duplicate-<id>_<hex>`` for a copy of reaction ``<id>``. None of these carry
    anything from the submitter, so ``apply_reaction_updates`` does not keep them.

    The match is on shape alone, so a submitter's own ID of one of these shapes (a
    bare 32-character lowercase hex string, for example) is taken for a placeholder
    and not kept.

    Args:
        reaction_id: A reaction_id as found in a submitted dataset.

    Returns:
        True if ``reaction_id`` matches one of the editor's generated shapes.
    """
    return bool(
        _EDITOR_PLACEHOLDER_ID_RE.fullmatch(reaction_id)
        or _EDITOR_NEW_ID_RE.fullmatch(reaction_id)
        or _EDITOR_DUPLICATE_ID_RE.fullmatch(reaction_id)
    )


def _keep_submitted_reaction_id(reaction: reaction_pb2.Reaction) -> bool:
    """Records the reaction's current reaction_id as a ``CUSTOM`` reaction identifier.

    The identifier is ``CUSTOM`` with ``details`` set to
    ``SUBMITTED_REACTION_ID_DETAILS``, and is not added again when an identical one
    is already present. Empty, canonical, and editor placeholder IDs are not kept.

    Args:
        reaction: Reaction message whose reaction_id is about to be replaced.

    Returns:
        True if the reaction_id is kept, whether added now or already present as
        an identifier.
    """
    old_id = reaction.reaction_id
    if (
        not old_id
        or _REACTION_ID_RE.fullmatch(old_id)
        or is_editor_placeholder_id(old_id)
    ):
        return False
    custom = reaction_pb2.ReactionIdentifier.CUSTOM
    if not any(
        identifier.type == custom
        and identifier.details == SUBMITTED_REACTION_ID_DETAILS
        and identifier.value == old_id
        for identifier in reaction.identifiers
    ):
        reaction.identifiers.add(
            type=custom, details=SUBMITTED_REACTION_ID_DETAILS, value=old_id
        )
    return True


def apply_reaction_updates(
    reaction: reaction_pb2.Reaction,
    *,
    new_id: str | None,
    keep_submitted_ids: bool = False,
) -> bool:
    """Applies per-reaction updates in place using a pre-computed reaction ID.

    Splitting ID generation out of this function lets a streaming caller
    allocate IDs in a cheap pre-pass (e.g. from a Parquet ``reaction_id``
    column) and inject them here without re-deriving them.

    Args:
        reaction: Reaction message to mutate.
        new_id: Pre-computed reaction_id to assign, or ``None`` to leave the
            existing ID untouched.
        keep_submitted_ids: If True, a non-empty, non-canonical reaction_id
            replaced by ``new_id`` is kept as a ``CUSTOM`` reaction identifier
            with ``details`` set to ``SUBMITTED_REACTION_ID_DETAILS``, unless
            ``is_editor_placeholder_id`` matches it.

    Returns:
        True if the reaction was modified.
    """
    modified = False
    kept_submitted_id = False
    if new_id is not None:
        if keep_submitted_ids:
            kept_submitted_id = _keep_submitted_reaction_id(reaction)
        reaction.reaction_id = new_id
        modified = True
    if modified:
        event = reaction.provenance.record_modified.add()
        event.time.value = datetime.datetime.now(datetime.UTC).isoformat(
            timespec="seconds"
        )
        event.person.username = _USERNAME
        event.person.email = _EMAIL
        event.details = "Automatic updates from the submission pipeline."
        if kept_submitted_id:
            event.details += (
                " The replaced reaction_id is kept as a"
                f" {SUBMITTED_REACTION_ID_DETAILS} identifier."
            )
    return modified


def apply_cross_reference_substitutions(
    reaction: reaction_pb2.Reaction, id_substitutions: dict[str, str]
) -> None:
    """Rewrites reaction_ids referenced in ``reaction`` via the substitution map."""
    if not id_substitutions:
        return
    for reaction_input in reaction.inputs.values():
        for component in reaction_input.components:
            for preparation in component.preparations:
                if preparation.reaction_id in id_substitutions:
                    preparation.reaction_id = id_substitutions[preparation.reaction_id]
        for crude_component in reaction_input.crude_components:
            if crude_component.reaction_id in id_substitutions:
                crude_component.reaction_id = id_substitutions[
                    crude_component.reaction_id
                ]


def update_dataset(
    dataset: dataset_pb2.Dataset, *, keep_submitted_ids: bool = False
) -> None:
    """Updates a Dataset message.

    Current updates:
      * Sets dataset_id if not already canonical.
      * Sets reaction_id on each Reaction if not already canonical, and
        appends a record_modified provenance event for any modified Reaction.
      * With ``keep_submitted_ids``, keeps each replaced reaction_id as a
        reaction identifier (see ``apply_reaction_updates``).
      * Rewrites reaction_id cross-references between Reactions in the dataset.

    Args:
        dataset: dataset_pb2.Dataset message.
        keep_submitted_ids: Passed to ``apply_reaction_updates``.

    Raises:
        KeyError: if the dataset has not been validated and there exists a
            cross-referenced reaction_id in any Reaction that is not defined
            elsewhere in the Dataset.
    """
    assign_dataset_id(dataset)
    new_ids, id_substitutions = assign_id_substitutions(
        r.reaction_id for r in dataset.reactions
    )
    for reaction, new_id in zip(dataset.reactions, new_ids, strict=True):
        apply_reaction_updates(
            reaction, new_id=new_id, keep_submitted_ids=keep_submitted_ids
        )
    for reaction in dataset.reactions:
        apply_cross_reference_substitutions(reaction, id_substitutions)


def update_parquet_dataset(
    input_path: str | os.PathLike[str],
    output_path: str | os.PathLike[str],
    *,
    dataset_id: str,
    keep_submitted_ids: bool = False,
) -> None:
    """Applies ``update_dataset`` to Parquet ``input_path``, writing to ``output_path``.

    Two passes over ``input_path``:

    * Pass 1 reads only the ``reaction_id`` column (no Reaction decode) to
      pre-allocate canonical reaction IDs and build the cross-reference map.
    * Pass 2 streams full Reactions, applies per-reaction updates and
      cross-reference rewrites, and writes them via ``DatasetWriter``.

    Peak memory is bounded by one row group plus the ID maps. The caller is
    responsible for choosing ``output_path`` based on the resolved ``dataset_id``
    (call ``assign_dataset_id`` on the input header first to learn it) and for
    any atomic-rename / validation dance — keeping the rename outside lets the
    caller validate the written file before publishing it.

    Args:
        input_path: Path to the input Parquet dataset.
        output_path: Path to write the updated Parquet dataset to.
        dataset_id: Resolved dataset_id to write into the output footer.
        keep_submitted_ids: Passed to ``apply_reaction_updates``.
    """
    header = parquet.DatasetView(input_path)
    new_ids, id_substitutions = assign_id_substitutions(
        parquet.DatasetView(input_path).iter_reaction_ids()
    )
    with parquet.DatasetWriter(
        output_path,
        name=header.name,
        description=header.description,
        dataset_id=dataset_id,
    ) as writer:
        reactions = parquet.DatasetView(input_path).reactions
        for reaction, new_id in zip(reactions, new_ids, strict=True):
            apply_reaction_updates(
                reaction, new_id=new_id, keep_submitted_ids=keep_submitted_ids
            )
            apply_cross_reference_substitutions(reaction, id_substitutions)
            writer.write(reaction)

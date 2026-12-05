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

r"""Converts between ORD Datasets and text files of reaction SMILES or CXSMILES.

The direction follows ``--input``: an ORD Dataset (``.pb``, ``.pbtxt``, or ``.json``,
optionally gzipped, or ``.parquet``) is exported, and anything else is imported.

**Import** reads one reaction per line, written
``<reaction SMILES>[ |<CXSMILES extension>|][<whitespace><title>]``. Blank lines and
lines starting with ``#`` are skipped. Each line becomes a skeleton Reaction: reactants
and agents are components of one input, products are the products of one outcome, and
the line's reaction SMILES is kept as a ``REACTION_SMILES`` or ``REACTION_CXSMILES``
identifier, atom maps included. Agents get the ``REAGENT`` role, since a reaction SMILES
does not say which is a solvent or a catalyst. A title is kept as a ``CUSTOM``
identifier. Amounts, conditions, and everything else ORD records are not in the format,
so the reactions validate only once provenance is added (``--email``,
``--created-date``, and a depositor name) and are skeletons to fill in.

**Export** writes one reaction SMILES per reaction, followed by a tab and the
``reaction_id`` when there is one. Only structures and reaction roles are written: a
recorded ``REACTION_CXSMILES`` or ``REACTION_SMILES`` identifier, atom maps included,
otherwise one generated from the components. Solvents and catalysts are written as
agents beside reagents, and amounts, conditions, workups, measurements, provenance,
notes, and components without a readable structure are lost.

Example usage::

    python -m ord_schema.convert.scripts.convert_reaction_smiles \
        --input reactions.smi --output dataset.pbtxt \
        --name "Amide couplings" --description "Imported from reactions.smi" \
        --email me@example.com --created-date 2026-12-04

    python -m ord_schema.convert.scripts.convert_reaction_smiles \
        --input dataset.pb.gz --output reactions.smi
"""

import argparse
import pathlib
import re
import sys
from collections.abc import Callable, Sequence

from rdkit import Chem
from rdkit.Chem import rdChemReactions, rdmolfiles

from ord_schema import atomic_io, datasets, message_helpers, validations
from ord_schema.logging import get_logger
from ord_schema.proto import dataset_pb2, reaction_pb2

logger = get_logger(__name__)

# The structural subset of a CXSMILES extension, as message_helpers.canonical_smiles
# writes it: stereo groups and coordinate bonds, without coordinates or atom labels.
_CX_STRUCTURAL_FIELDS = (
    rdmolfiles.CXSmilesFields.CX_ENHANCEDSTEREO
    | rdmolfiles.CXSmilesFields.CX_COORDINATE_BONDS
)

# The details message_helpers.reaction_from_smiles writes.
EXTRACTED_FROM_REACTION_SMILES = "Extracted from reaction SMILES"
TITLE_DETAILS = "Title in a reaction SMILES file"

EXPORT_LOSS_NOTE = (
    "Only structures and reaction roles are exported. Amounts, conditions, workups, "
    "measurements, provenance, and notes are not written; solvents and catalysts are "
    "written as agents beside reagents; components without a readable structure are "
    "left out."
)

# Dataset suffixes that datasets.load_dataset and datasets.save_dataset read and write
# gzipped as well as plain. Parquet is the other dataset format, and it has no gzipped
# form.
_MESSAGE_SUFFIXES = frozenset(
    message_format.value for message_format in message_helpers.MessageFormat
)
_DATASET_FORMATS = ".pb, .pbtxt, or .json, optionally gzipped, or .parquet"

# Roles generate_reaction_smiles writes: reactants, agents, and products. UNSPECIFIED
# reads as a reactant or a product there, so it counts as written here too.
_WRITTEN_INPUT_ROLES = frozenset(
    {
        reaction_pb2.ReactionRole.REACTANT,
        reaction_pb2.ReactionRole.REAGENT,
        reaction_pb2.ReactionRole.SOLVENT,
        reaction_pb2.ReactionRole.CATALYST,
        reaction_pb2.ReactionRole.UNSPECIFIED,
    }
)
_WRITTEN_PRODUCT_ROLES = frozenset(
    {reaction_pb2.ReactionRole.PRODUCT, reaction_pb2.ReactionRole.UNSPECIFIED}
)

# An f: field in a CXSMILES extension: dot-joined fragment indices, groups separated by
# commas. Fields after it start with a letter or a symbol, never a digit. Atom labels
# escape their commas, so ",f:" cannot occur inside one.
_FRAGMENT_GROUPS_PATTERN = re.compile(r"(?:^|,)f:(\d+(?:\.\d+)*(?:,\d+(?:\.\d+)*)*)")


# ---------------------------------------------------------------------------
# Parsing and building
# ---------------------------------------------------------------------------


def _fragment_groups(extension: str | None) -> list[list[int]]:
    """Returns the fragment groups declared by a CXSMILES extension's ``f:`` field.

    Args:
        extension: The ``|...|`` block, or None.

    Returns:
        One list of fragment indices per group; empty when there is no ``f:`` field.
    """
    if not extension:
        return []
    match = _FRAGMENT_GROUPS_PATTERN.search(extension.strip().strip("|"))
    if not match:
        return []
    return [
        [int(index) for index in group.split(".")]
        for group in match.group(1).split(",")
    ]


def _group_fragments(
    reaction: rdChemReactions.ChemicalReaction, groups: list[list[int]]
) -> rdChemReactions.ChemicalReaction:
    """Combines the templates of a reaction that CXSMILES fragment groups join.

    Fragments are numbered in the order they are written, across reactants, agents, and
    products, which is the order RDKit adds templates and the atoms within them.

    Args:
        reaction: Parsed reaction, one template per dot-separated fragment unless the
            SMILES grouped some with parentheses.
        groups: Fragment indices from :func:`_fragment_groups`.

    Returns:
        A new reaction in which each group is one template.

    Raises:
        ValueError: If a group names a fragment the reaction does not have, or joins
            fragments with different roles.
    """
    roles = (reaction.GetReactants(), reaction.GetAgents(), reaction.GetProducts())
    # (role index, template index) of each fragment, in written order.
    owners: list[tuple[int, int]] = []
    for role_index, templates in enumerate(roles):
        for template_index, template in enumerate(templates):
            num_fragments = len(Chem.GetMolFrags(template, sanitizeFrags=False))
            owners.extend([(role_index, template_index)] * num_fragments)
    # Each template's group label is the first template of its group.
    labels = {owner: owner for owner in owners}
    for group in groups:
        if max(group) >= len(owners):
            raise ValueError(
                f"fragment group {group} names fragment {max(group)}, but the reaction "
                f"has {len(owners)} fragments"
            )
        members = {labels[owners[index]] for index in group}
        if len({role_index for role_index, _ in members}) > 1:
            raise ValueError(
                f"fragment group {group} joins fragments with different reaction roles"
            )
        target = min(members)
        for owner, label in labels.items():
            if label in members:
                labels[owner] = target
    grouped = rdChemReactions.ChemicalReaction()
    adders = (
        grouped.AddReactantTemplate,
        grouped.AddAgentTemplate,
        grouped.AddProductTemplate,
    )
    for role_index, templates in enumerate(roles):
        combined: dict[tuple[int, int], Chem.Mol] = {}
        for template_index, template in enumerate(templates):
            label = labels[(role_index, template_index)]
            if label in combined:
                combined[label] = Chem.CombineMols(combined[label], template)
            else:
                combined[label] = Chem.Mol(template)
        for mol in combined.values():
            adders[role_index](mol)
    return grouped


def parse_reaction_smiles(reaction_smiles: str) -> rdChemReactions.ChemicalReaction:
    """Parses a reaction SMILES or CXSMILES, keeping fragments an ``f:`` group joins.

    RDKit's reaction parser reads a CXSMILES extension's stereo groups and coordinate
    bonds but not its fragment groups, so ``[Na+].[Cl-]>>... |f:0.1|`` would read as two
    reactants. The templates of each group are combined into one, which keeps a salt one
    component.

    Args:
        reaction_smiles: A reaction SMILES or CXSMILES.

    Returns:
        The parsed reaction, unsanitized, as RDKit's reaction parser leaves it.

    Raises:
        ValueError: If RDKit cannot read the value, it has no molecules, or an ``f:``
            group names a fragment the reaction does not have or crosses roles.
    """
    try:
        reaction = rdChemReactions.ReactionFromSmarts(reaction_smiles, useSmiles=True)
    except (ValueError, RuntimeError) as error:
        # RDKit raises RuntimeError, not ValueError, for a malformed extension block.
        raise ValueError(
            f"cannot read reaction SMILES {reaction_smiles!r}: {error}"
        ) from error
    if not (
        reaction.GetNumReactantTemplates()
        or reaction.GetNumAgentTemplates()
        or reaction.GetNumProductTemplates()
    ):
        raise ValueError(f"reaction SMILES has no molecules: {reaction_smiles!r}")
    _, extension = message_helpers.split_cxsmiles_extension(reaction_smiles)
    groups = _fragment_groups(extension)
    if not groups:
        return reaction
    return _group_fragments(reaction, groups)


def write_reaction_smiles(reaction: rdChemReactions.ChemicalReaction) -> str:
    """Writes a reaction CXSMILES that :func:`parse_reaction_smiles` reads back.

    Atom maps are kept. The extension holds only stereo groups and coordinate bonds, so
    coordinates and wedging from a drawing are not carried into it. A multi-fragment
    agent is written as one agent per fragment, since RDKit's reaction parser rejects
    ``(...)`` in the agent block; multi-fragment reactants and products keep theirs.

    Templates are written in the order given, not canonically: RDKit numbers the
    extension against the order templates were added, and canonical output sorts them,
    which puts stereo groups on the wrong atoms.

    Args:
        reaction: The reaction to write.

    Returns:
        A reaction SMILES, with an extension block only where the structures need one.
    """
    written = rdChemReactions.ChemicalReaction()
    for mol in reaction.GetReactants():
        written.AddReactantTemplate(mol)
    for mol in reaction.GetAgents():
        for fragment in Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False):
            written.AddAgentTemplate(fragment)
    for mol in reaction.GetProducts():
        written.AddProductTemplate(mol)
    params = Chem.SmilesWriteParams()
    params.canonical = False
    return rdChemReactions.ReactionToCXSmiles(written, params, _CX_STRUCTURAL_FIELDS)


def reaction_from_rdkit(
    rdkit_reaction: rdChemReactions.ChemicalReaction,
    *,
    details: str,
    input_key: str,
) -> reaction_pb2.Reaction:
    """Builds a skeleton Reaction holding the structures and roles of a parsed reaction.

    Builds what :func:`message_helpers.reaction_from_smiles` builds, from a parsed
    reaction: a string loses fragment groups and cannot carry a multi-fragment agent.
    Reactants and agents are components of one input, agents with the ``REAGENT`` role,
    and products are the products of one outcome. Each structure is written through
    :func:`message_helpers.canonical_smiles` without its atom maps.

    Args:
        rdkit_reaction: The parsed reaction; not modified.
        details: ``details`` of each component's identifier and unmeasured amount,
            saying where the structure came from.
        input_key: Key of the one reaction input.

    Returns:
        A Reaction with no identifiers.
    """
    rdkit_reaction = rdChemReactions.ChemicalReaction(rdkit_reaction)
    rdChemReactions.RemoveMappingNumbersFromReactions(rdkit_reaction)
    message = reaction_pb2.Reaction()
    reaction_input = message.inputs[input_key]
    for role, mols in (
        (reaction_pb2.ReactionRole.REACTANT, rdkit_reaction.GetReactants()),
        (reaction_pb2.ReactionRole.REAGENT, rdkit_reaction.GetAgents()),
    ):
        for mol in mols:
            component = reaction_input.components.add(reaction_role=role)
            _add_structure(component, mol, details)
            component.amount.unmeasured.type = component.amount.unmeasured.CUSTOM
            component.amount.unmeasured.details = details
    outcome = message.outcomes.add()
    for mol in rdkit_reaction.GetProducts():
        product = outcome.products.add(reaction_role=reaction_pb2.ReactionRole.PRODUCT)
        _add_structure(product, mol, details)
    return message


def _add_structure(
    component: reaction_pb2.Compound | reaction_pb2.ProductCompound,
    mol: Chem.Mol,
    details: str,
) -> None:
    """Adds a canonical SMILES or CXSMILES identifier for ``mol`` to a component."""
    smiles = message_helpers.canonical_smiles(mol)
    component.identifiers.add(
        value=smiles,
        type=message_helpers.smiles_identifier_type(smiles),
        details=details,
    )


def add_reaction_smiles_identifier(
    message: reaction_pb2.Reaction, reaction_smiles: str
) -> None:
    """Records a reaction SMILES on a Reaction, typed and flagged to match its value.

    Args:
        message: Reaction to add the identifier to.
        reaction_smiles: A reaction SMILES or CXSMILES.
    """
    bare, extension = message_helpers.split_cxsmiles_extension(reaction_smiles)
    identifier = message.identifiers.add(
        value=reaction_smiles,
        type=(
            reaction_pb2.ReactionIdentifier.REACTION_CXSMILES
            if extension
            else reaction_pb2.ReactionIdentifier.REACTION_SMILES
        ),
    )
    if validations.has_atom_mapping(bare):
        identifier.is_mapped = True


def _split_line(line: str) -> tuple[str, str]:
    """Splits a line into its reaction SMILES, with any extension, and its title.

    Args:
        line: A non-blank line.

    Returns:
        ``(reaction_smiles, title)``; the title is empty when the line has none.

    Raises:
        ValueError: If an extension block opens and never closes.
    """
    smiles, *tail = line.split(maxsplit=1)
    rest = tail[0].strip() if tail else ""
    if rest.startswith("|"):
        end = rest.find("|", 1)
        if end == -1:
            raise ValueError(f"CXSMILES extension is not closed: {line!r}")
        smiles = f"{smiles} {rest[: end + 1]}"
        rest = rest[end + 1 :].strip()
    return smiles, rest


def reaction_from_line(line: str) -> reaction_pb2.Reaction:
    """Builds a skeleton Reaction from one line of a reaction SMILES file.

    Args:
        line: ``<reaction SMILES>[ |<extension>|][<whitespace><title>]``.

    Returns:
        A Reaction holding the line's structures and roles, its reaction SMILES as an
        identifier, and its title, if any, as a ``CUSTOM`` identifier.

    Raises:
        ValueError: If the line does not hold a readable reaction SMILES.
    """
    reaction_smiles, title = _split_line(line)
    message = reaction_from_rdkit(
        parse_reaction_smiles(reaction_smiles),
        details=EXTRACTED_FROM_REACTION_SMILES,
        input_key="from_reaction_smiles",
    )
    add_reaction_smiles_identifier(message, reaction_smiles)
    if title:
        message.identifiers.add(
            type=reaction_pb2.ReactionIdentifier.CUSTOM,
            details=TITLE_DETAILS,
            value=title,
        )
    return message


def read_reaction_smiles(path: str | pathlib.Path) -> list[reaction_pb2.Reaction]:
    """Reads a text file of reaction SMILES or CXSMILES, one reaction per line.

    Args:
        path: File to read. Blank lines and lines starting with ``#`` are skipped.

    Returns:
        One skeleton Reaction per line; see :func:`reaction_from_line`.

    Raises:
        ValueError: If a line is not a readable reaction SMILES; the message names the
            line.
    """
    reactions = []
    with pathlib.Path(path).open(encoding="utf-8") as file:
        for line_number, line in enumerate(file, start=1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            try:
                reactions.append(reaction_from_line(stripped))
            except ValueError as error:
                raise ValueError(f"{path}, line {line_number}: {error}") from error
    return reactions


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------


def _count_unstructured(reaction: reaction_pb2.Reaction) -> int:
    """Counts components an exported reaction SMILES would carry but cannot read."""
    count = 0
    for reaction_input in reaction.inputs.values():
        for component in reaction_input.components:
            if component.reaction_role in _WRITTEN_INPUT_ROLES:
                count += message_helpers.smiles_from_compound(component) is None
    for outcome in reaction.outcomes:
        for product in outcome.products:
            if product.reaction_role in _WRITTEN_PRODUCT_ROLES:
                count += message_helpers.smiles_from_compound(product) is None
    return count


def reaction_smiles_for_export(reaction: reaction_pb2.Reaction) -> str:
    """Returns the reaction SMILES a Reaction is exported as.

    A recorded ``REACTION_CXSMILES``, then ``REACTION_SMILES``, wins, since it can carry
    atom maps that generation cannot reconstruct. It is trimmed to the SMILES and its
    extension block, which keeps text RDKit reads as a name out of the line, and one
    RDKit cannot read is passed over. Otherwise one is generated from the components by
    :func:`message_helpers.generate_reaction_smiles`: reactants, then reagents,
    solvents, and catalysts as agents, then products. Components without a readable
    structure are left out with a warning, as are amounts, conditions, and every other
    field.

    Args:
        reaction: Reaction message.

    Returns:
        A reaction SMILES or CXSMILES.

    Raises:
        ValueError: If nothing recorded is readable and nothing can be generated: no
            reactant and no product has a readable structure.
    """
    for identifier_type in (
        reaction_pb2.ReactionIdentifier.REACTION_CXSMILES,
        reaction_pb2.ReactionIdentifier.REACTION_SMILES,
    ):
        for identifier in reaction.identifiers:
            if identifier.type != identifier_type or not identifier.value.strip():
                continue
            try:
                reaction_smiles, _ = _split_line(identifier.value)
                parse_reaction_smiles(reaction_smiles)
            except ValueError as error:
                logger.warning(
                    "%s: passing over an unreadable recorded reaction SMILES: %s",
                    reaction.reaction_id or "reaction",
                    error,
                )
                continue
            return reaction_smiles
    unstructured = _count_unstructured(reaction)
    reaction_smiles = message_helpers.generate_reaction_smiles(
        reaction, allow_incomplete=True
    )
    if unstructured:
        logger.warning(
            "%s: %d component(s) without a readable structure left out",
            reaction.reaction_id or "reaction",
            unstructured,
        )
    return reaction_smiles


def write_reaction_smiles_file(
    reactions: Sequence[reaction_pb2.Reaction], path: str | pathlib.Path
) -> int:
    """Writes reactions to a text file, one reaction SMILES per line.

    Each line is the reaction SMILES from :func:`reaction_smiles_for_export`, followed
    by a tab and the ``reaction_id`` when there is one. Reactions that cannot be written
    are skipped with a warning.

    Args:
        reactions: Reactions to write.
        path: Output file.

    Returns:
        The number of reactions written.
    """
    lines = []
    for reaction in reactions:
        try:
            reaction_smiles = reaction_smiles_for_export(reaction)
        except ValueError as error:
            logger.warning(
                "Skipping %s: %s", reaction.reaction_id or "a reaction", error
            )
            continue
        lines.append(
            f"{reaction_smiles}\t{reaction.reaction_id}"
            if reaction.reaction_id
            else reaction_smiles
        )
    with atomic_io.atomic_path(path) as temp_path:
        pathlib.Path(temp_path).write_text(
            "".join(f"{line}\n" for line in lines), encoding="utf-8"
        )
    return len(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def is_dataset_path(path: str | pathlib.Path) -> bool:
    """Returns whether a path names a serialized ORD Dataset, judged by its suffix."""
    suffixes = pathlib.Path(path).suffixes
    if suffixes[-1:] == [".parquet"]:
        return True
    if suffixes[-1:] == [".gz"]:
        suffixes = suffixes[:-1]
    return bool(suffixes) and suffixes[-1] in _MESSAGE_SUFFIXES


def _is_gzipped_parquet(path: pathlib.Path) -> bool:
    """Returns whether a path ends in ``.parquet.gz``, which no dataset reader takes."""
    return path.suffixes[-2:] == [".parquet", ".gz"]


def add_conversion_arguments(parser: argparse.ArgumentParser) -> None:
    """Adds the arguments shared by the reaction format converters."""
    parser.add_argument(
        "--input",
        required=True,
        help="File to convert. An ORD Dataset is exported; anything else is imported.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help=f"File to write: an ORD Dataset when importing ({_DATASET_FORMATS}).",
    )
    group = parser.add_argument_group("import options")
    group.add_argument("--name", default="", help="Dataset name.")
    group.add_argument("--description", default="", help="Dataset description.")
    group.add_argument(
        "--email",
        default="",
        help="Depositor email for each reaction's record_created.person. ORD requires "
        "one.",
    )
    group.add_argument(
        "--person-name",
        default="",
        help="Depositor name for each reaction's record_created.person.",
    )
    group.add_argument(
        "--username",
        default="",
        help="Depositor username for each reaction's record_created.person.",
    )
    group.add_argument(
        "--orcid",
        default="",
        help="Depositor ORCID iD for each reaction's record_created.person.",
    )
    group.add_argument(
        "--created-date",
        default="",
        help="Each reaction's record_created.time (e.g. 2026-12-04). ORD requires one.",
    )
    group.add_argument(
        "--no-validate",
        action="store_true",
        help="Write the imported dataset without validating it.",
    )


def build_dataset(
    reactions: Sequence[reaction_pb2.Reaction], args: argparse.Namespace
) -> dataset_pb2.Dataset:
    """Assembles imported reactions into a Dataset, adding provenance from the CLI.

    Args:
        reactions: Imported reactions; modified in place.
        args: Parsed arguments from :func:`add_conversion_arguments`.

    Returns:
        The Dataset.
    """
    person = reaction_pb2.Person(
        email=args.email,
        name=args.person_name,
        username=args.username,
        orcid=args.orcid,
    )
    for reaction in reactions:
        record_created = reaction.provenance.record_created
        if person.ListFields():
            record_created.person.CopyFrom(person)
        if args.created_date:
            record_created.time.value = args.created_date
        if not record_created.ListFields():
            reaction.provenance.ClearField("record_created")
        if not reaction.provenance.ListFields():
            reaction.ClearField("provenance")
    return dataset_pb2.Dataset(
        name=args.name, description=args.description, reactions=reactions
    )


def run(
    args: argparse.Namespace,
    *,
    read: Callable[[pathlib.Path], list[reaction_pb2.Reaction]],
    write: Callable[[Sequence[reaction_pb2.Reaction], pathlib.Path], int],
    format_name: str,
) -> None:
    """Runs a conversion in the direction ``--input`` implies, exiting on failure.

    Args:
        args: Parsed arguments from :func:`add_conversion_arguments`.
        read: Reads the format into skeleton Reactions.
        write: Writes Reactions in the format and returns how many it wrote.
        format_name: The format's name, for messages.
    """
    input_path = pathlib.Path(args.input)
    output_path = pathlib.Path(args.output)
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    for path in (input_path, output_path):
        if _is_gzipped_parquet(path):
            logger.error("Parquet datasets cannot be gzipped: %s", path)
            sys.exit(1)
    if is_dataset_path(input_path):
        if is_dataset_path(output_path):
            logger.error("Exactly one of --input and --output must be an ORD Dataset")
            sys.exit(1)
        dataset = datasets.load_dataset(input_path, as_dataset=True)
        logger.warning("Exporting to %s. %s", format_name, EXPORT_LOSS_NOTE)
        try:
            count = write(dataset.reactions, output_path)
        except ValueError as error:
            logger.error("%s", error)  # noqa: TRY400  (a traceback adds nothing here)
            sys.exit(1)
        logger.info(
            "Wrote %d of %d reaction(s) to %s",
            count,
            len(dataset.reactions),
            output_path,
        )
        return
    if not is_dataset_path(output_path):
        logger.error(
            "--output must be an ORD Dataset (%s) when --input is not one: %s",
            _DATASET_FORMATS,
            output_path,
        )
        sys.exit(1)
    try:
        reactions = read(input_path)
    except ValueError as error:
        logger.error("%s", error)  # noqa: TRY400  (a traceback adds nothing here)
        sys.exit(1)
    dataset = build_dataset(reactions, args)
    logger.info(
        "Imported %d reaction(s) from %s. They hold structures and reaction roles "
        "only: amounts, conditions, and outcomes beyond product structures are not in "
        "the format, and agents are recorded as reagents.",
        len(dataset.reactions),
        format_name,
    )
    if not args.no_validate:
        try:
            validations.validate_datasets({"_COMBINED": dataset})
        except validations.ValidationError as error:
            logger.error(  # noqa: TRY400  (a traceback adds nothing here)
                "Validation failed (use --no-validate to write anyway):\n%s\n"
                "Imported reactions validate once --name, --description, --email, "
                "--created-date, and one of --person-name, --username, or --orcid are "
                "given.",
                error,
            )
            sys.exit(1)
    datasets.save_dataset(dataset, output_path)
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), output_path)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert between ORD Datasets and files of reaction SMILES or "
        "CXSMILES, one per line."
    )
    add_conversion_arguments(parser)
    return parser.parse_args(argv)


def main(args: argparse.Namespace) -> None:
    """Entry point for the reaction SMILES converter."""
    run(
        args,
        read=read_reaction_smiles,
        write=write_reaction_smiles_file,
        format_name="reaction SMILES",
    )


if __name__ == "__main__":
    main(parse_args())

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

r"""Converts a SURF file to an ORD Dataset (.pbtxt or .pb).

Each SURF row becomes one ORD Reaction; see ord_schema.convert.surf for the mapping and
the SURF version it follows.

Example usage::

    python -m ord_schema.convert.scripts.convert_surf_to_ord \
        --input reactions.tsv \
        --output reactions.pbtxt \
        --description "Minisci alkylations from the literature" \
        --email me@example.com --person-name "Ada Lovelace" \
        --created-date 2024-01-15
"""

import argparse
import pathlib
import sys

from ord_schema import message_helpers, validations
from ord_schema.convert import surf
from ord_schema.logging import get_logger
from ord_schema.proto import reaction_pb2

logger = get_logger(__name__)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Convert a SURF file to an ORD Dataset (.pbtxt or .pb)."
    )
    parser.add_argument("--input", required=True, help="Path to the SURF file.")
    parser.add_argument(
        "--output",
        default=None,
        help="Output path for the ORD Dataset (*.pbtxt or *.pb). "
        "Defaults to <input stem>.pbtxt beside the input.",
    )
    parser.add_argument(
        "--name", default="", help="Dataset name. Defaults to the input file stem."
    )
    parser.add_argument("--description", default="", help="Dataset description.")
    parser.add_argument(
        "--username",
        default="",
        help="Depositor username for record_created.person, on rows whose "
        "provenance cell names no one.",
    )
    parser.add_argument(
        "--person-name",
        default="",
        help="Depositor display name for record_created.person, on rows whose "
        "provenance cell names no one. Distinct from --name.",
    )
    parser.add_argument(
        "--orcid",
        default="",
        help="Depositor ORCID iD for record_created.person, on rows whose "
        "provenance cell names no one.",
    )
    parser.add_argument(
        "--email",
        default="",
        help="Depositor email for record_created.person, on rows whose provenance "
        "cell names no one. ORD requires email on record_created.",
    )
    parser.add_argument(
        "--created-date",
        default="",
        help="record_created.time for every reaction (e.g. 2024-01-15). ORD "
        "requires a time on record_created.",
    )
    parser.add_argument(
        "--yields-as-fractions",
        action="store_true",
        help="Read yields as fractions of 1 instead of the percentages SURF specifies.",
    )
    parser.add_argument(
        "--no-validate",
        action="store_true",
        help="Skip ORD schema validation of the converted dataset.",
    )
    return parser.parse_args(argv)


def _validation_hints(error_text: str) -> str:
    """Returns CLI flag hints for ORD validation gaps a SURF file cannot fill."""
    text = error_text.lower()
    hints = []
    if "user email is required for record_created" in text:
        hints.append(
            "Pass --email for rows whose provenance cell has no email address."
        )
    if (
        "must have record_created defined" in text
        or "recordevent must have `time` specified" in text
    ):
        hints.append("Pass --created-date; SURF has no record creation time.")
    if "must carry a utc offset" in text:
        hints.append(
            "Give --created-date a UTC offset, as in 2026-12-01T09:00:00+00:00, or "
            "pass a date alone."
        )
    if "person must have at least one of `username`, `name`, or `orcid`" in text:
        hints.append("Pass --person-name, --username, or --orcid.")
    if "description" in text:
        hints.append("Pass --description; SURF has no dataset description.")
    if not hints:
        return ""
    return "Hint:\n" + "\n".join(f"  • {hint}" for hint in hints)


def main(args: argparse.Namespace) -> None:
    """Entry point for the SURF → ORD converter."""
    logger.info(
        "*** The ORD repository uses the CC-BY-SA license. Do not push converted "
        "data to ord-data unless you hold the authority to relicense it. ***"
    )
    input_path = pathlib.Path(args.input)
    if not input_path.is_file():
        logger.error("Input file not found: %s", input_path)
        sys.exit(1)
    depositor = reaction_pb2.Person(
        username=args.username,
        name=args.person_name,
        orcid=args.orcid,
        email=args.email,
    )
    try:
        dataset = surf.read_surf(
            input_path,
            name=args.name or input_path.stem,
            description=args.description,
            depositor=depositor if depositor.ListFields() else None,
            created_date=args.created_date,
            yields_as_fractions=args.yields_as_fractions,
        )
    except ValueError as error:
        logger.error("Could not read %s: %s", input_path, error)  # noqa: TRY400 — a traceback is noise for a malformed header
        sys.exit(1)

    if not args.no_validate:
        try:
            validations.validate_datasets({"_COMBINED": dataset})
        except validations.ValidationError as error:
            message = f"Validation failed (use --no-validate to write anyway):\n{error}"
            hint = _validation_hints(str(error))
            if hint:
                message = f"{message}\n{hint}"
            logger.error("%s", message)  # noqa: TRY400 — a traceback is noise for validation errors
            sys.exit(1)

    output_path = (
        pathlib.Path(args.output) if args.output else input_path.with_suffix(".pbtxt")
    )
    message_helpers.save_message(dataset, output_path)
    logger.info("Wrote %d reaction(s) to %s", len(dataset.reactions), output_path)


if __name__ == "__main__":
    main(parse_args())

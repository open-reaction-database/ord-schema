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
"""Adds one templated sub-message per spreadsheet row to a Reaction."""

import argparse
import pathlib

from ord_schema import message_helpers, templating
from ord_schema.logging import get_logger
from ord_schema.proto import reaction_pb2

logger = get_logger(__name__)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Add one templated sub-message per spreadsheet row to a Reaction"
    )
    parser.add_argument(
        "--reaction", required=True, help="Path to the Reaction to extend"
    )
    parser.add_argument(
        "--field",
        required=True,
        help="Dot-separated path to a repeated message field of the Reaction, e.g. "
        "outcomes, observations, or conditions.temperature.measurements",
    )
    parser.add_argument(
        "--template",
        required=True,
        help="Path to a pbtxt file defining one element of the field",
    )
    parser.add_argument(
        "--spreadsheet",
        required=True,
        help="Path to a spreadsheet file with a header row matching template "
        "placeholders",
    )
    parser.add_argument("--output", required=True, help="Filename for output Reaction")
    parser.add_argument(
        "--no-validate",
        action="store_true",
        help="If set, do not validate the extended Reaction",
    )
    return parser.parse_args(argv)


def main(args: argparse.Namespace) -> None:
    """Extends a Reaction from a sub-message template and spreadsheet, then saves it."""
    reaction = message_helpers.load_message(args.reaction, reaction_pb2.Reaction)
    template_string = pathlib.Path(args.template).read_text(encoding="utf-8")
    df = templating.load_spreadsheet(args.spreadsheet)
    logger.info(
        "adding %d %s from %s and %s",
        len(df),
        args.field,
        args.template,
        args.spreadsheet,
    )
    reaction = templating.add_submessages(
        reaction,
        field_path=args.field,
        template_string=template_string,
        df=df,
        validate=not args.no_validate,
    )
    logger.info("writing extended Reaction to %s", args.output)
    message_helpers.save_message(reaction, args.output)


if __name__ == "__main__":
    main(parse_args())

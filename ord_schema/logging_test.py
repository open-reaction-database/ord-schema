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
"""Tests for ord_schema.logging.

Each test runs in a fresh interpreter: pytest installs its own handlers on the root
logger, so root logging state can only be observed outside the test process.
"""

import re
import subprocess
import sys
import textwrap

import pytest


def _run(code: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-c", textwrap.dedent(code)],
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize(
    "statement",
    [
        "import ord_schema.message_helpers",
        "from ord_schema import validations",
    ],
)
def test_import_leaves_logging_untouched(statement: str) -> None:
    result = _run(
        f"""
        import logging
        {statement}
        print(
            logging.root.handlers,
            logging.getLevelName(logging.root.level),
            logging.getLevelName(logging.getLogger("ord_schema.validations").level),
        )
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout == "[] WARNING NOTSET\n"


@pytest.mark.parametrize(
    ("level", "expected"),
    [
        ("INFO", "ord_schema.validations|library\napplication|application\n"),
        ("WARNING", ""),
    ],
)
def test_application_controls_library_logging(level: str, expected: str) -> None:
    result = _run(
        f"""
        import logging
        import ord_schema.message_helpers
        from ord_schema import validations
        logging.basicConfig(level=logging.{level}, format="%(name)s|%(message)s")
        validations.logger.info("library")
        logging.getLogger("application").info("application")
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stderr == expected


def test_configure_logging() -> None:
    result = _run(
        """
        import logging
        from ord_schema.logging import configure_logging
        configure_logging()
        logging.getLogger("ord_schema.validations").info("library")
        logging.getLogger("third_party").info("hidden")
        """
    )
    assert result.returncode == 0, result.stderr
    assert re.fullmatch(r"INFO \S+ \S+ <string>:5: library\n", result.stderr)


def test_get_logger_configures_logging() -> None:
    result = _run(
        """
        import logging
        from ord_schema.logging import get_logger
        get_logger("application").info("application")
        logging.getLogger("ord_schema.validations").info("library")
        """
    )
    assert result.returncode == 0, result.stderr
    assert re.fullmatch(
        r"INFO \S+ \S+ <string>:4: application\nINFO \S+ \S+ <string>:5: library\n",
        result.stderr,
    )

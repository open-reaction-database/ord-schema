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
def test_import_leaves_root_logger_untouched(statement: str) -> None:
    result = _run(
        f"""
        import logging
        {statement}
        print(logging.root.handlers, logging.getLevelName(logging.root.level))
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout == "[] WARNING\n"


def test_application_basic_config_takes_effect_after_import() -> None:
    result = _run(
        """
        import logging
        import ord_schema.message_helpers
        from ord_schema import validations
        logging.basicConfig(level=logging.INFO, format="%(name)s|%(message)s")
        logging.getLogger("application").info("visible")
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stderr == "application|visible\n"


def test_configure_logging() -> None:
    result = _run(
        """
        from ord_schema.logging import configure_logging, get_logger
        configure_logging()
        get_logger("application").info("visible")
        """
    )
    assert result.returncode == 0, result.stderr
    assert result.stderr.startswith("INFO ")
    assert result.stderr.endswith(" <string>:4: visible\n")

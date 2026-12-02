# Copyright 2022 Open Reaction Database Project Authors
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
"""Logging utilities.

Library modules log through ``logging.getLogger(__name__)`` and leave handlers and
levels to the application. Entry points call :func:`configure_logging` or
:func:`get_logger` to send records to stderr.
"""

import logging

from rdkit import RDLogger

_FORMAT = "%(levelname)s %(asctime)s %(filename)s:%(lineno)d: %(message)s"


def silence_rdkit_logs(pattern: str = "rdApp.*") -> None:
    """Disables noisy RDKit logs."""
    # RDKit's type stubs omit ``DisableLog``; suppress the ty warning here so
    # every caller doesn't have to carry its own ``ty: ignore`` comment.
    RDLogger.DisableLog(pattern)  # ty: ignore[unresolved-attribute]


def configure_logging() -> None:
    """Shows ord_schema INFO records, by default on stderr in the ord_schema format.

    Like :func:`logging.basicConfig`, installs the stderr handler only if the root
    logger has none; otherwise records go to the handlers already there. Sets the
    ``ord_schema`` logger to INFO and leaves the root level alone, so under the
    default WARNING third-party INFO records stay quiet.
    """
    logging.basicConfig(format=_FORMAT)
    logging.getLogger("ord_schema").setLevel(logging.INFO)


def get_logger(name: str, level: int = logging.INFO) -> logging.Logger:
    """Calls :func:`configure_logging` and returns the named logger set to ``level``.

    For entry points: calling it configures the root logger, so library code uses
    ``logging.getLogger`` instead.

    Args:
        name: Logger name, usually the caller's ``__name__``.
        level: Level set on the logger itself. It takes precedence over the root
            level, so INFO records reach the root handler under the default WARNING.
            The logger is shared, so this applies to every caller holding it.

    Returns:
        The shared logger from ``logging.getLogger(name)``.
    """
    configure_logging()
    logger = logging.getLogger(name)
    logger.setLevel(level)
    return logger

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

Library modules get named loggers from :func:`get_logger` and leave the root logger
to the application. Command-line entry points call :func:`configure_logging` to send
records to stderr.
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
    """Installs a root stderr handler with the ord_schema format, for entry points.

    Like :func:`logging.basicConfig`, this does nothing if the root logger already
    has handlers. It leaves the root level alone, so under the default WARNING
    third-party INFO records stay quiet while loggers from :func:`get_logger` emit
    at their own level.
    """
    logging.basicConfig(format=_FORMAT)


def get_logger(name: str, level: int = logging.INFO) -> logging.Logger:
    """Returns the named Logger set to ``level``, leaving the root logger untouched.

    Until the application installs a handler, for example with
    :func:`configure_logging`, only WARNING and above reach stderr, unformatted,
    through :data:`logging.lastResort`.

    Args:
        name: Logger name, usually the caller's ``__name__``.
        level: Level set on the logger itself. It takes precedence over the root
            level, so INFO records reach a root handler under the default WARNING.
            The logger is shared, so this applies to every caller holding it.

    Returns:
        The shared logger from ``logging.getLogger(name)``.
    """
    logger = logging.getLogger(name)
    logger.setLevel(level)
    return logger

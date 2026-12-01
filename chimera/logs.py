#!/usr/bin/env python3
"""Logging for Chimera.

Every module logs to its own logger, ``logging.getLogger(__name__)``, under the
``chimera`` logger. The library never configures logging: a program that
imports Chimera decides what is shown. The command line calls
:func:`setup_logging`, which shows the messages on the console at the level
chosen with ``--verbose``, and writes the full log of every subject next to
its parcellation (:func:`subject_log`).

The subject being processed is added to every record as ``record.subject``
(an empty string outside :func:`subject_log`), so the messages of subjects
processed in parallel can be told apart.
"""

import logging
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime

from rich.console import Console
from rich.logging import RichHandler

LOGGER_NAME = "chimera"

# Console level for each --verbose value (0 = quiet, 1 = normal, 2 = debug)
VERBOSITY_LEVELS = {0: logging.WARNING, 1: logging.INFO, 2: logging.DEBUG}

FILE_FORMAT = "%(asctime)s %(levelname)-8s %(name)s: %(message)s"

# Subject processed by the current thread
_subject: ContextVar[str] = ContextVar("chimera_subject", default="")


class SubjectFilter(logging.Filter):
    """Add the subject being processed to the records, as ``record.subject``."""

    def filter(self, record: logging.LogRecord) -> bool:
        subject = _subject.get()
        record.__dict__["subject"] = subject
        record.__dict__["subject_prefix"] = f"[{subject}] " if subject else ""
        return True


class ThreadFilter(logging.Filter):
    """Keep only the records emitted by one thread."""

    def __init__(self, thread_id: int):
        super().__init__()
        self.thread_id = thread_id

    def filter(self, record: logging.LogRecord) -> bool:
        return record.thread == self.thread_id


def verbosity_level(verbosity: int) -> int:
    """Logging level of the console for a ``--verbose`` value."""
    return VERBOSITY_LEVELS[min(max(int(verbosity), 0), 2)]


def setup_logging(verbosity: int = 0, console: Console | None = None) -> Console:
    """Show the messages of Chimera on the console.

    Only the ``chimera`` logger is configured, so the messages of other
    packages are left as they are. The logger lets every record through and
    the console handler keeps those of the chosen level, so the subject log
    files (:func:`subject_log`) get the debug messages whatever the verbosity.
    Calling it again replaces the previous console handler.

    Parameters
    ----------
    verbosity : int
        0 shows the warnings and errors, 1 also the steps of every subject
        and 2 also the debug messages (commands, table sizes ...).

    console : rich.console.Console, optional
        Console to write to. Give the console of the progress bar, so the
        messages are printed above the bar instead of breaking it.

    Returns
    -------
    rich.console.Console
        The console the messages are written to.
    """
    if console is None:
        console = Console()

    logger = logging.getLogger(LOGGER_NAME)
    for handler in list(logger.handlers):
        if getattr(handler, "_chimera_console", False):
            logger.removeHandler(handler)

    handler = RichHandler(
        console=console,
        level=verbosity_level(verbosity),
        show_path=verbosity >= 2,
        markup=False,
        rich_tracebacks=True,
    )
    handler._chimera_console = True  # type: ignore[attr-defined]
    handler.setFormatter(logging.Formatter("%(subject_prefix)s%(message)s"))
    handler.addFilter(SubjectFilter())

    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG)

    # The records are handled here, not again by the handlers of the root logger
    logger.propagate = False

    return console


@contextmanager
def subject_log(subject: str, log_file: str | None = None) -> Iterator[None]:
    """Tag the records of the current thread with a subject, and log them to a file.

    Parameters
    ----------
    subject : str
        Identifier of the subject, added to the records as ``record.subject``.

    log_file : str, optional
        File that receives every record the current thread emits to the
        ``chimera`` logger while the context is open. The file is appended
        to, so it keeps the log of the previous runs. It only gets the records
        the ``chimera`` logger lets through: :func:`setup_logging` lets all of
        them through.
    """
    token = _subject.set(subject)
    handler = None
    logger = logging.getLogger(LOGGER_NAME)

    if log_file is not None:
        # Separates the runs in the file
        with open(log_file, "a", encoding="utf-8") as f:
            f.write(
                f"\n===== {subject}: "
                f"{datetime.now().isoformat(timespec='seconds')} =====\n"
            )

        handler = logging.FileHandler(log_file, mode="a", encoding="utf-8")
        handler.setLevel(logging.DEBUG)
        handler.setFormatter(logging.Formatter(FILE_FORMAT))
        handler.addFilter(ThreadFilter(threading.get_ident()))
        logger.addHandler(handler)

    try:
        yield
    finally:
        if handler is not None:
            logger.removeHandler(handler)
            handler.close()
        _subject.reset(token)

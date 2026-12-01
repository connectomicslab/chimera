"""Tests of chimera.logs: console set-up and per-subject log files."""

import io
import logging
import threading
from typing import cast

import pytest
from rich.console import Console

from chimera.logs import LOGGER_NAME, setup_logging, subject_log, verbosity_level

log = logging.getLogger("chimera.test")


@pytest.fixture(autouse=True)
def _restore_chimera_logger():
    """Leave the chimera logger as each test found it."""
    logger = logging.getLogger(LOGGER_NAME)
    handlers, level, propagate = list(logger.handlers), logger.level, logger.propagate
    yield
    for handler in list(logger.handlers):
        if handler not in handlers:
            logger.removeHandler(handler)
    logger.setLevel(level)
    logger.propagate = propagate


def _console():
    return Console(file=io.StringIO(), width=200, color_system=None)


def _output(console: Console) -> str:
    """What was written to a console made by _console."""
    return cast(io.StringIO, console.file).getvalue()


def test_verbosity_levels():
    assert verbosity_level(0) == logging.WARNING
    assert verbosity_level(1) == logging.INFO
    assert verbosity_level(2) == logging.DEBUG
    assert verbosity_level(5) == logging.DEBUG
    assert verbosity_level(-1) == logging.WARNING


def test_console_shows_the_chosen_level():
    console = setup_logging(1, console=_console())
    log.debug("hidden debug")
    log.info("shown info")
    out = _output(console)
    assert "shown info" in out
    assert "hidden debug" not in out


def test_setup_logging_replaces_its_console_handler():
    setup_logging(0, console=_console())
    console = setup_logging(1, console=_console())
    marked = [
        h
        for h in logging.getLogger(LOGGER_NAME).handlers
        if getattr(h, "_chimera_console", False)
    ]
    assert len(marked) == 1
    log.info("once")
    assert _output(console).count("once") == 1


def test_console_messages_carry_the_subject():
    console = setup_logging(1, console=_console())
    with subject_log("sub-01_ses-V1"):
        log.info("inside")
    log.info("outside")
    lines = _output(console).splitlines()
    assert any("[sub-01_ses-V1] inside" in line for line in lines)
    assert any("outside" in line and "[sub-" not in line for line in lines)


def test_subject_log_gets_the_debug_messages_whatever_the_console(tmp_path):
    console = setup_logging(0, console=_console())
    log_file = tmp_path / "sub-01_atlas-chimeraX.log"

    with subject_log("sub-01", str(log_file)):
        log.debug("a debug message")
        log.warning("a warning")

    text = log_file.read_text()
    assert "===== sub-01:" in text
    assert "a debug message" in text
    assert "a warning" in text
    assert "a debug message" not in _output(console)

    # The handler is removed when the subject is done, and the file is appended to
    log.warning("after the subject")
    with subject_log("sub-01", str(log_file)):
        log.info("second run")
    text = log_file.read_text()
    assert "after the subject" not in text
    assert text.count("===== sub-01:") == 2
    assert "second run" in text


def test_subject_logs_of_parallel_threads_stay_apart(tmp_path):
    setup_logging(0, console=_console())
    barrier = threading.Barrier(2)

    def work(subject):
        with subject_log(subject, str(tmp_path / f"{subject}.log")):
            barrier.wait()
            for i in range(20):
                log.info("%s message %d", subject, i)
            barrier.wait()

    threads = [threading.Thread(target=work, args=(s,)) for s in ("sub-01", "sub-02")]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    one = (tmp_path / "sub-01.log").read_text()
    two = (tmp_path / "sub-02.log").read_text()
    assert one.count("sub-01 message") == 20 and "sub-02" not in one
    assert two.count("sub-02 message") == 20 and "sub-01" not in two


def test_library_is_silent_without_setup(capsys):
    # Importing chimera adds a NullHandler and sets nothing up: the info
    # messages are not printed (Python's last-resort handler shows warnings).
    import chimera  # noqa: F401

    logger = logging.getLogger(LOGGER_NAME)
    assert any(isinstance(h, logging.NullHandler) for h in logger.handlers)
    log.info("not shown")
    captured = capsys.readouterr()
    assert "not shown" not in captured.out + captured.err

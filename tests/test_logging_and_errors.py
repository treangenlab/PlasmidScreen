"""Quiet-mode logging and input/error-path coverage."""
from __future__ import annotations

import logging
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from typer.testing import CliRunner

from plasmidScreen.cli import app
from plasmidScreen.lib.exceptions import InputError, KrakenError
from plasmidScreen.lib.logging_util import configure_logging
from plasmidScreen.lib.seqio_util import open_text_maybe_gzip
from plasmidScreen.src.plasmidScreen import Workflow
from plasmidScreen import api as api_mod

runner = CliRunner()


def test_configure_logging_quiet_raises_level() -> None:
    configure_logging(quiet=False, force=True)
    assert logging.getLogger().level == logging.INFO
    configure_logging(quiet=True, force=True)
    assert logging.getLogger().level == logging.ERROR


def test_configure_logging_verbose_enables_debug() -> None:
    configure_logging(verbose=True, force=True)
    assert logging.getLogger().level == logging.DEBUG
    configure_logging(quiet=True, verbose=True, force=True)
    assert logging.getLogger().level == logging.ERROR


def test_configure_logging_preserves_host_handlers() -> None:
    """Library/CLI reconfigure must not wipe application logging handlers."""
    root = logging.getLogger()
    host = logging.StreamHandler()
    host.set_name("host-app-handler")
    root.addHandler(host)
    try:
        configure_logging(quiet=False, force=True)
        configure_logging(quiet=True, force=True)
        assert host in root.handlers
        assert sum(1 for h in root.handlers if getattr(h, "_plasmid_screen_handler", False)) == 1
    finally:
        root.removeHandler(host)
        host.close()


def test_run_screen_does_not_reconfigure_logging() -> None:
    """API quiet_mode must not call configure_logging (wipes / takes over logging)."""
    from plasmidScreen import api as api_mod

    assert not hasattr(api_mod, "configure_logging")
    # Defensive: even if re-imported later, run_screen body must not invoke it.
    source = Path(api_mod.__file__).read_text(encoding="utf-8")
    assert "configure_logging(" not in source


@pytest.mark.parametrize("quiet_mode", [True, False])
def test_run_screen_preserves_host_logging(
    tmp_path: Path,
    quiet_mode: bool,
    monkeypatch: pytest.MonkeyPatch,
    request: pytest.FixtureRequest,
) -> None:
    """Calling the API must leave host and package logging state intact."""

    root = logging.getLogger()
    pkg_logger = logging.getLogger("plasmidScreen")

    host = logging.StreamHandler()
    host.set_name("host-app-handler")
    request.addfinalizer(host.close)

    monkeypatch.setattr(root, "level", logging.DEBUG)
    monkeypatch.setattr(root, "handlers", [*root.handlers, host])

    initial_pkg_level = pkg_logger.level
    initial_pkg_handlers = list(pkg_logger.handlers)
    initial_pkg_propagate = pkg_logger.propagate
    expected_root_handlers = list(root.handlers)

    with patch.object(api_mod, "Workflow") as wf_cls:
        wf_cls.return_value.run.return_value = "fake_run"
        result = api_mod.run_screen(
            fasta_file=tmp_path / "reads.fa",
            seq_type=1,
            kraken_db=tmp_path / "db",
            run_codon_usage=False,
            quiet_mode=quiet_mode,
        )

    assert result == "fake_run"
    wf_cls.return_value.run.assert_called_once()

    assert root.level == logging.DEBUG
    assert root.handlers == expected_root_handlers
    assert host in root.handlers

    assert pkg_logger.level == initial_pkg_level
    assert pkg_logger.handlers == initial_pkg_handlers
    assert pkg_logger.propagate == initial_pkg_propagate

def test_open_text_maybe_gzip_missing_file(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="not found"):
        with open_text_maybe_gzip(tmp_path / "missing.fa"):
            pass


def test_open_text_maybe_gzip_bad_gzip(tmp_path: Path) -> None:
    bad = tmp_path / "bad.fa.gz"
    bad.write_bytes(b"not-gzip-data")
    with pytest.raises(InputError, match="Invalid gzip"):
        with open_text_maybe_gzip(bad) as handle:
            handle.read()


def test_workflow_missing_fasta(tmp_path: Path) -> None:
    wf = Workflow(
        str(tmp_path / "nope.fa"),
        1,
        str(tmp_path / "out.txt"),
        kraken_db=str(tmp_path / "db"),
        threads=1,
        kraken_raw_output=str(tmp_path / "k.out"),
        run_kraken=False,
        run_codon_usage=False,
    )
    with pytest.raises(InputError, match="sequence file not found"):
        wf.run()


def test_workflow_empty_fasta(tmp_path: Path) -> None:
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    wf = Workflow(
        str(empty),
        1,
        str(tmp_path / "out.txt"),
        kraken_db=str(tmp_path / "db"),
        threads=1,
        kraken_raw_output=str(tmp_path / "k.out"),
        run_kraken=False,
        run_codon_usage=False,
    )
    with pytest.raises(InputError, match="sequence file is empty"):
        wf.run()


def test_workflow_missing_kraken_output(tmp_path: Path, sample_fasta: Path) -> None:
    wf = Workflow(
        str(sample_fasta),
        1,
        str(tmp_path / "out.txt"),
        kraken_db=str(tmp_path / "db"),
        threads=1,
        kraken_raw_output=str(tmp_path / "missing_kraken.out"),
        run_kraken=False,
        run_codon_usage=False,
    )
    with pytest.raises(InputError, match="classifications file not found"):
        wf.run()


@patch("plasmidScreen.src.plasmidScreen.subprocess.run")
def test_run_kraken_missing_binary(
    mock_run: MagicMock,
    sample_fasta: Path,
    tmp_path: Path,
) -> None:
    mock_run.side_effect = FileNotFoundError("kraken2")
    (tmp_path / "kraken_db").mkdir()
    wf = Workflow(
        str(sample_fasta),
        1,
        str(tmp_path / "out.txt"),
        kraken_db=str(tmp_path / "kraken_db"),
        threads=1,
        kraken_raw_output=None,
        run_kraken=True,
        run_codon_usage=False,
    )
    with pytest.raises(KrakenError, match="not found"):
        wf.run()


@patch("plasmidScreen.cli.run_screen")
def test_cli_quiet_passes_quiet_mode(mock_run: MagicMock) -> None:
    mock_run.return_value = MagicMock(overall_synthetic_count=0, per_read=[])
    result = runner.invoke(
        app,
        [
            "screen",
            "reads.fa",
            "report.txt",
            "kraken_db",
            "--skip-codon-usage",
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.output
    assert mock_run.call_args.kwargs["quiet_mode"] is True


@patch("plasmidScreen.cli.run_screen")
def test_cli_default_is_verbose(mock_run: MagicMock) -> None:
    mock_run.return_value = MagicMock(overall_synthetic_count=0, per_read=[])
    result = runner.invoke(
        app,
        ["screen", "reads.fa", "report.txt", "kraken_db", "--skip-codon-usage"],
    )
    assert result.exit_code == 0, result.output
    assert mock_run.call_args.kwargs["quiet_mode"] is False


@patch("plasmidScreen.cli.run_screen")
def test_cli_maps_input_error_to_exit_1(mock_run: MagicMock) -> None:
    mock_run.side_effect = InputError("Input sequence file not found: reads.fa")
    result = runner.invoke(
        app,
        ["screen", "reads.fa", "report.txt", "kraken_db", "--skip-codon-usage"],
    )
    assert result.exit_code == 1
    assert "not found" in result.output.lower() or "not found" in str(result.exception).lower()

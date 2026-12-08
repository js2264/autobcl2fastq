"""Tests for the ``autobcl2fastq run`` command line."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest
import yaml
from click.testing import CliRunner

from autobcl2fastq.cli import cli

from .test_pipeline import _make_archive


def _invoke(tmp_path: Path, indices_txt: Path, *args: str):
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "config_dir": str(tmp_path / "config"),
                "data_dir": str(tmp_path / "data"),
                "state_dir": str(tmp_path / "state"),
                "working_dir": str(tmp_path / "work"),
                "resources_dir": str(indices_txt.parent),
                "users_conf_file": None,
            }
        )
    )
    with patch("autobcl2fastq.notifier.Notifier"):
        return CliRunner().invoke(cli, ["--config", str(config), "run", *args])


def test_run_slurm_overrides(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    archive = _make_archive(tmp_path, "PPMS29_1_251126.tar", [3], 8)
    result = _invoke(
        tmp_path,
        indices_txt,
        *("--url", str(archive), "--samplesheet", str(raw_tsv), "--sequencer", "nvq"),
        *("--partition", "common", "--qos", "normal", "--time", "24:00:00"),
        *("--cpus", "40", "--mem", "128G", "--dry-run"),
    )
    assert result.exit_code == 0, result.output

    script = (tmp_path / "data" / "sbatch" / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    for line in (
        "#SBATCH --partition=common\n",
        "#SBATCH --qos=normal\n",
        "#SBATCH --time=24:00:00\n",
        "#SBATCH --cpus-per-task=40\n",
        "#SBATCH --mem=128G\n",
        'THREADS="38"\n',
        "_nvq_",
        'DESTINATION="/pasteur/gaia/projets/p02/Rsg_reads/novaseq_runs/"\n',
    ):
        assert line in script


def test_run_reads_dir_override(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    result = _invoke(
        tmp_path,
        indices_txt,
        *("--url", str(archive), "--samplesheet", str(raw_tsv), "--sequencer", "nvq"),
        *("--reads-dir", "/pasteur/elsewhere/", "--dry-run"),
    )
    assert result.exit_code == 0, result.output

    script = (tmp_path / "data" / "sbatch" / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert 'DESTINATION="/pasteur/elsewhere/"\n' in script


def test_run_defaults_untouched(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    result = _invoke(
        tmp_path, indices_txt, "--url", str(archive), "--samplesheet", str(raw_tsv), "--dry-run"
    )
    assert result.exit_code == 0, result.output

    script = (tmp_path / "data" / "sbatch" / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert "#SBATCH --qos=fast\n" in script
    assert "#SBATCH --cpus-per-task=20\n" in script
    assert 'THREADS="18"\n' in script
    assert "#SBATCH --time" not in script
    assert 'DESTINATION="/pasteur/gaia/projets/p02/Rsg_reads/nextseq_runs/"\n' in script


def test_run_rejects_bad_time(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    result = _invoke(
        tmp_path,
        indices_txt,
        *("--url", str(archive), "--samplesheet", str(raw_tsv), "--time", "24h"),
    )
    assert result.exit_code == 2
    assert "not a Slurm time" in result.output


def test_run_unparseable_archive(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    bad = tmp_path / "bad.tar"
    bad.write_bytes(b"not a tar")
    result = _invoke(tmp_path, indices_txt, "--url", str(bad), "--samplesheet", str(raw_tsv))
    assert result.exit_code == 1
    assert "Error" in result.output


def test_run_accepts_run_folder(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    from .test_pipeline import _NVX_RUN, _make_run_folder

    run_dir = _make_run_folder(tmp_path / "work" / "runs", _NVX_RUN, [3], 8)
    result = _invoke(
        tmp_path, indices_txt, "--url", str(run_dir), "--samplesheet", str(raw_tsv), "--dry-run"
    )
    assert result.exit_code == 0, result.output
    assert (tmp_path / "data" / "sbatch" / "261119_0273_B25C2Y5LT4_3.sh").exists()


def test_run_missing_source(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    result = _invoke(
        tmp_path, indices_txt, "--url", str(tmp_path / "nope"), "--samplesheet", str(raw_tsv)
    )
    assert result.exit_code == 2
    assert "does not exist" in result.output


def test_run_barcode_mismatches(tmp_path: Path, indices_txt: Path, raw_tsv: Path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    result = _invoke(
        tmp_path,
        indices_txt,
        *("--url", str(archive), "--samplesheet", str(raw_tsv)),
        *("--barcode-mismatches", "2,1", "--dry-run"),
    )
    assert result.exit_code == 0, result.output
    script = (tmp_path / "data" / "sbatch" / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert "    --barcode-mismatches 2,1 \\\n" in script


@pytest.mark.parametrize("value", ["3", "2,", "2;1", "two", "2,1,3"])
def test_run_rejects_bad_barcode_mismatches(
    tmp_path: Path, indices_txt: Path, raw_tsv: Path, value: str
):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    result = _invoke(
        tmp_path,
        indices_txt,
        *("--url", str(archive), "--samplesheet", str(raw_tsv)),
        *("--barcode-mismatches", value),
    )
    assert result.exit_code == 2
    assert "comma-separated per index read" in result.output

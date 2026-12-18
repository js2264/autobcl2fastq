"""Tests for autobcl2fastq.pipeline (DemuxPipeline)."""

from __future__ import annotations

import gzip
import json
import re
import shutil
import subprocess
from collections.abc import Sequence
from pathlib import Path
from unittest.mock import patch

import pytest

from autobcl2fastq.pipeline import (
    DemuxPipeline,
    RunInfo,
    bases_mask,
    delivery_dir,
    read_cycles,
    umi_layout,
)
from autobcl2fastq.samplesheet import IndexPlan, UmiDesign

# ---------------------------------------------------------------------------
# RunInfo
# ---------------------------------------------------------------------------


def test_run_info_properties():
    info = RunInfo.from_url("https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AACLHW3M5__ts.tar")
    assert info.run_id == "230516_116_AACLHW3M5"
    assert info.run_name == "230516_VH00537_116_AACLHW3M5"


# ---------------------------------------------------------------------------
# DemuxPipeline._render
# ---------------------------------------------------------------------------


def test_render_template(tmp_settings, tmp_path: Path):
    """_render should produce a valid bash script at the expected path."""
    # Create a minimal samplesheet
    ss = tmp_path / "SampleSheet.csv"
    ss.write_text("[Header]\n[Data]\n")

    # Create a minimal resources dir so the template's resources_dir is valid
    res_dir = tmp_path / "data"
    res_dir.mkdir()
    tmp_settings.resources_dir = res_dir

    run_info = RunInfo.from_url(
        "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"
    )
    tmp_settings.ensure_dirs()

    pipeline = DemuxPipeline(tmp_settings)
    sbatch_path = pipeline._render(run_info, ss)

    assert sbatch_path.exists()
    content = sbatch_path.read_text()

    # Check key Jinja2 variables were rendered
    assert "230516_116_AATEST123" in content
    assert "AATEST123" in content
    assert "#SBATCH --cpus-per-task=20" in content
    assert "#SBATCH --mem=48G" in content
    assert "module purge" in content
    assert "bcl2fastq" in content


def test_render_includes_all_modules(tmp_settings, tmp_path: Path):
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path
    tmp_settings.ensure_dirs()

    run_info = RunInfo.from_url(
        "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"
    )
    pipeline = DemuxPipeline(tmp_settings)
    sbatch_path = pipeline._render(run_info, ss)
    content = sbatch_path.read_text()

    for mod in tmp_settings.hpc.modules:
        assert mod in content, f"Module {mod} not found in rendered script"


# ---------------------------------------------------------------------------
# DemuxPipeline.run — submit path (mocked)
# ---------------------------------------------------------------------------


def test_run_submits_and_records(tmp_settings, tmp_path: Path):
    """pipeline.run() should call sbatch and insert a DB record."""
    ss = tmp_path / "ss.csv"
    ss.write_text("[Header]\nDate,230516\n[Data]\n")
    tmp_settings.resources_dir = tmp_path

    url = "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"

    with (
        patch.object(DemuxPipeline, "_stage_bcl"),
        patch.object(DemuxPipeline, "_submit", return_value="12345"),
        patch("autobcl2fastq.pipeline.SamplesheetManager") as MockMgr,
    ):
        MockMgr.return_value.fetch_and_fix.return_value = ss
        pipeline = DemuxPipeline(tmp_settings)
        job_id = pipeline.run(url, samplesheet_path=ss)

    assert job_id == "12345"

    from autobcl2fastq.state import StateDB

    db = StateDB(tmp_settings.db_path)
    record = db.get_run("230516_116_AATEST123")
    assert record is not None
    assert record.slurm_jobid == "12345"
    assert record.state == "submitted"


def test_run_dry_run(tmp_settings, tmp_path: Path):
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path

    url = "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"

    with (
        patch.object(DemuxPipeline, "_stage_bcl"),
        patch.object(DemuxPipeline, "_submit") as mock_submit,
        patch("autobcl2fastq.pipeline.SamplesheetManager") as MockMgr,
    ):
        MockMgr.return_value.fetch_and_fix.return_value = ss
        pipeline = DemuxPipeline(tmp_settings)
        result = pipeline.run(url, samplesheet_path=ss, dry_run=True)

    assert result == "dry-run"
    mock_submit.assert_not_called()


def test_render_sequencer_nxq_default(tmp_settings, tmp_path: Path):
    """Default sequencer uses nxq rename pattern."""
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path
    tmp_settings.ensure_dirs()

    run_info = RunInfo.from_url(
        "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"
    )
    pipeline = DemuxPipeline(tmp_settings)
    sbatch_path = pipeline._render(run_info, ss)
    content = sbatch_path.read_text()

    assert "_nxq_\\1" in content
    assert "_nvq_" not in content


def test_render_sequencer_nvq(tmp_settings, tmp_path: Path):
    """nvq sequencer uses NovaSeq rename pattern."""
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path
    tmp_settings.ensure_dirs()

    run_info = RunInfo.from_url(
        "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"
    )
    pipeline = DemuxPipeline(tmp_settings)
    sbatch_path = pipeline._render(run_info, ss, sequencer="nvq")
    content = sbatch_path.read_text()

    assert "_nvq_\\1" in content
    assert "_nxq_" not in content


# ---------------------------------------------------------------------------
# Delivery folder
# ---------------------------------------------------------------------------

_NEXTSEQ = "/pasteur/gaia/projets/p02/Rsg_reads/nextseq_runs/"
_NOVASEQ = "/pasteur/gaia/projets/p02/Rsg_reads/novaseq_runs/"


@pytest.mark.parametrize(
    ("reads_dir", "sequencer", "expected"),
    [
        (_NEXTSEQ, "nxq", _NEXTSEQ),
        (_NEXTSEQ, "nvq", _NOVASEQ),
        (_NEXTSEQ.rstrip("/"), "nvq", _NOVASEQ),
        ("/pasteur/reads/", "nvq", "/pasteur/novaseq_runs/"),
    ],
)
def test_delivery_dir(reads_dir: str, sequencer: str, expected: str):
    assert delivery_dir(reads_dir, sequencer) == expected


@pytest.mark.parametrize(
    ("sequencer", "override", "expected"),
    [("nxq", None, _NEXTSEQ), ("nvq", None, _NOVASEQ), ("nvq", "/elsewhere/", "/elsewhere/")],
)
def test_render_destination(tmp_settings, tmp_path: Path, sequencer, override, expected):
    """NovaSeq runs are synced to novaseq_runs/ unless a reads_dir is given."""
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path
    tmp_settings.reads_dir = _NEXTSEQ
    tmp_settings.ensure_dirs()

    pipeline = DemuxPipeline(tmp_settings)
    content = pipeline._render(
        RunInfo.from_url(_URL), ss, sequencer=sequencer, reads_dir=override
    ).read_text()

    assert f'DESTINATION="{expected}"\n' in content


# ---------------------------------------------------------------------------
# Index reads + Undetermined split
# ---------------------------------------------------------------------------

_URL = "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AATEST123__ts.tar"


def _render_script(tmp_settings, tmp_path: Path, **kwargs) -> str:
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path
    tmp_settings.ensure_dirs()
    pipeline = DemuxPipeline(tmp_settings)
    return pipeline._render(RunInfo.from_url(_URL), ss, **kwargs).read_text()


def _step_code(script: str, step: str) -> str:
    """Return the shell code of a numbered step (e.g. "2", "5b") of the rendered script."""
    m = re.search(rf"^# {step}\. .*?^# -+\n(.*?)(?=^# -+\n# \d|\Z)", script, re.M | re.S)
    assert m, f"step {step} not found"
    return m.group(1)


def _run_step(code: str, working_dir: Path, run_id: str) -> None:
    prelude = f'log() {{ :; }}; WORKING_DIR="{working_dir}"; RUN_ID="{run_id}"; THREADS=2\n'
    subprocess.run(["bash", "-euo", "pipefail", "-c", prelude + code], check=True)


def _write_fq(path: Path, reads: list[tuple[str, str]], read_nb: int, seq: str = "ACGT") -> None:
    with gzip.open(path, "wt") as fh:
        for name, bc in reads:
            fh.write(f"@{name} {read_nb}:N:0:{bc}\n{seq}\n+\n{'F' * len(seq)}\n")


def _read_names(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return [line.split()[0][1:] for i, line in enumerate(fh) if i % 4 == 0]


def test_render_index_reads_kept_local(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path)

    assert "--create-fastq-for-index-reads" in content
    assert "--exclude='*_I[12].fq.gz'" in content
    assert "--exclude='*_UMI.fq.gz'" in content
    assert "--exclude='/Undetermined/'" in content
    # Remote chmod skips folders collaborators may own
    assert "-user \\$(id -un) -exec chmod" in content
    # QC only ever globs R1 files
    assert "_I1.fq.gz" not in _step_code(content, "3")
    assert "_I1.fq.gz" not in _step_code(content, "4")


def test_render_split_undetermined_disabled_by_default(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path)
    assert "Splitting Undetermined" not in content


def test_run_passes_split_undetermined_top(tmp_settings, tmp_path: Path):
    ss = tmp_path / "ss.csv"
    ss.write_text("")
    tmp_settings.resources_dir = tmp_path

    with (
        patch.object(DemuxPipeline, "_stage_bcl"),
        patch("autobcl2fastq.pipeline.SamplesheetManager") as MockMgr,
    ):
        MockMgr.return_value.fix.return_value = ss
        DemuxPipeline(tmp_settings).run(
            _URL, samplesheet_path=ss, split_undetermined_top=7, dry_run=True
        )

    content = (tmp_settings.sbatch_archive_dir / "230516_116_AATEST123.sh").read_text()
    assert "Splitting Undetermined reads by barcode pair (top 7)" in content


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_rename_step_handles_index_reads(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path)
    run_dir = Path(tmp_settings.working_dir) / "fastq" / "230516_116_AATEST123"
    (run_dir / "SB").mkdir(parents=True)
    names = [
        "SB/SB120_S1_R1_001.fastq.gz",
        "SB/SB120_S1_I1_001.fastq.gz",
        "SB/SB120_S1_I2_001.fastq.gz",
        "Undetermined_S0_R2_001.fastq.gz",
        "Undetermined_S0_I1_001.fastq.gz",
    ]
    for name in names:
        (run_dir / name).touch()

    _run_step(_step_code(content, "2"), Path(tmp_settings.working_dir), "230516_116_AATEST123")

    found = sorted(str(p.relative_to(run_dir)) for p in run_dir.rglob("*.fq.gz"))
    assert found == [
        "SB/SB120_nxq_I1.fq.gz",
        "SB/SB120_nxq_I2.fq.gz",
        "SB/SB120_nxq_R1.fq.gz",
        "Undetermined_nxq_I1.fq.gz",
        "Undetermined_nxq_R2.fq.gz",
    ]


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_split_undetermined_step(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path, split_undetermined_top=2)
    run_id = "230516_116_AATEST123"
    run_dir = Path(tmp_settings.working_dir) / "fastq" / run_id
    (run_dir / "Stats").mkdir(parents=True)
    # Mimic bcl2fastq's pretty-printed Stats.json; counts are summed across lanes.
    stats = {
        "UnknownBarcodes": [
            {"Lane": 1, "Barcodes": {"AAAA+CCCC": 40, "GGGG+TTTT": 30, "ACGT+ACGT": 5}},
            {"Lane": 2, "Barcodes": {"ACGT+ACGT": 50}},
        ]
    }
    (run_dir / "Stats" / "Stats.json").write_text(json.dumps(stats, indent=1))
    reads = [
        ("r1", "AAAA+CCCC"),
        ("r2", "GGGG+TTTT"),
        ("r3", "ACGT+ACGT"),
        ("r4", "AAAA+CCCC"),
    ]
    for nb in (1, 2):
        _write_fq(run_dir / f"Undetermined_nxq_R{nb}.fq.gz", reads, nb)

    _run_step(_step_code(content, "5b"), Path(tmp_settings.working_dir), run_id)

    undet = run_dir / "Undetermined"
    assert sorted(p.name for p in undet.iterdir()) == [
        "Undetermined_AAAA-CCCC_nxq_R1.fq.gz",
        "Undetermined_AAAA-CCCC_nxq_R2.fq.gz",
        "Undetermined_ACGT-ACGT_nxq_R1.fq.gz",
        "Undetermined_ACGT-ACGT_nxq_R2.fq.gz",
    ]
    for nb in (1, 2):
        assert _read_names(undet / f"Undetermined_AAAA-CCCC_nxq_R{nb}.fq.gz") == ["r1", "r4"]
        assert _read_names(undet / f"Undetermined_ACGT-ACGT_nxq_R{nb}.fq.gz") == ["r3"]
        # The full Undetermined files are left untouched
        assert _read_names(run_dir / f"Undetermined_nxq_R{nb}.fq.gz") == ["r1", "r2", "r3", "r4"]


# ---------------------------------------------------------------------------
# Local archives, lanes and Slurm time limit (e.g. one NovaSeq X lane)
# ---------------------------------------------------------------------------

_NVX_RUN = "261119_LH00922_0273_B25C2Y5LT4_3"


def _make_run_folder(
    root: Path,
    run_name: str,
    lanes: list[int],
    lane_count: int,
    reads: Sequence[tuple[int, bool]] = (),
) -> Path:
    run_dir = root / run_name
    for lane in lanes:
        cbcl = run_dir / "Data" / "Intensities" / "BaseCalls" / f"L{lane:03d}" / "C1.1"
        cbcl.mkdir(parents=True)
        (cbcl / f"L{lane:03d}_1.cbcl").write_bytes(b"\0")
    reads_xml = "".join(
        f'<Read Number="{nb}" NumCycles="{cycles}" IsIndexedRead="{"Y" if is_index else "N"}"/>'
        for nb, (cycles, is_index) in enumerate(reads, start=1)
    )
    (run_dir / "RunInfo.xml").write_text(
        f"<RunInfo><Run><Reads>{reads_xml}</Reads>"
        f'<FlowcellLayout LaneCount="{lane_count}" SurfaceCount="2"/></Run></RunInfo>'
    )
    return run_dir


def _make_archive(tmp_path: Path, name: str, lanes: list[int], lane_count: int) -> Path:
    """Tar a fake run folder, with Data/ first as in Biomics archives."""
    src = tmp_path / "src"
    _make_run_folder(src, _NVX_RUN, lanes, lane_count)
    archive = tmp_path / name
    subprocess.run(["tar", "-cf", str(archive), "-C", str(src), _NVX_RUN], check=True)
    shutil.rmtree(src)
    return archive


def test_run_info_from_name_keeps_lane_suffix():
    info = RunInfo.from_name(_NVX_RUN, url="x")
    assert info.run_hash == "B25C2Y5LT4_3"
    assert info.run_id == "261119_0273_B25C2Y5LT4_3"


def test_run_info_from_url_strips_archive_suffix():
    info = RunInfo.from_url("/data/260610_LH00452_0433_B23M5CKLT4.BCL.tar")
    assert info.run_name == "260610_LH00452_0433_B23M5CKLT4"
    assert info.run_hash == "B23M5CKLT4"


def test_run_info_from_archive_ignores_file_name(tmp_path: Path):
    archive = _make_archive(tmp_path, "PPMS29_1_251126.tar", [3], 8)
    info = RunInfo.from_source(str(archive))
    assert info.run_name == _NVX_RUN
    assert info.url == str(archive.resolve())


def test_run_info_from_archive_with_dot_prefix(tmp_path: Path):
    src = tmp_path / "src"
    _make_run_folder(src, _NVX_RUN, [3], 8)
    archive = tmp_path / "x.tar"
    subprocess.run(["tar", "-cf", str(archive), "-C", str(src / _NVX_RUN / ".."), "."], check=True)
    assert RunInfo.from_archive(archive).run_name == _NVX_RUN


def test_run_info_from_archive_bad_folder_name(tmp_path: Path):
    (tmp_path / "src" / "not_a_run").mkdir(parents=True)
    archive = tmp_path / "x.tar"
    subprocess.run(
        ["tar", "-cf", str(archive), "-C", str(tmp_path / "src"), "not_a_run"], check=True
    )
    with pytest.raises(ValueError, match="top-level folder 'not_a_run'"):
        RunInfo.from_archive(archive)


def test_detect_lanes(tmp_path: Path):
    from autobcl2fastq.pipeline import detect_lanes

    assert detect_lanes(_make_run_folder(tmp_path, "a", [3], 8)) == ([3], 8)
    assert detect_lanes(_make_run_folder(tmp_path, "b", [1, 2, 3, 4], 4)) == ([1, 2, 3, 4], 4)
    assert detect_lanes(tmp_path / "missing") == ([], None)


def test_render_time_limit(tmp_settings, tmp_path: Path):
    assert "#SBATCH --time" not in _render_script(tmp_settings, tmp_path)
    content = _render_script(tmp_settings, tmp_path, time_limit="24:00:00")
    assert "#SBATCH --time=24:00:00\n" in content


def _local_run(tmp_settings, indices_txt: Path, raw_tsv: Path, archive: Path, **kwargs) -> str:
    tmp_settings.resources_dir = indices_txt.parent
    tmp_settings.users_conf_file = None
    result = DemuxPipeline(tmp_settings).run(
        str(archive), samplesheet_path=raw_tsv, dry_run=True, **kwargs
    )
    assert result == "dry-run"
    return (tmp_settings.samplesheets_dir / "SampleSheet_261119_0273_B25C2Y5LT4_3.csv").read_text()


def test_run_local_archive_single_lane(tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path):
    """One NovaSeq X lane in an oddly named tar: extracted in place, Lane column added."""
    archive = _make_archive(tmp_path, "PPMS29_1_251126.tar", [3], 8)
    samplesheet = _local_run(tmp_settings, indices_txt, raw_tsv, archive, time_limit="24:00:00")

    # Extracted under runs/<run folder>, archive neither copied nor deleted
    runs_dir = Path(tmp_settings.working_dir) / "runs"
    assert sorted(p.name for p in runs_dir.iterdir()) == [_NVX_RUN]
    assert archive.exists()
    # Lane auto-detected
    data = samplesheet.split("[Data]\n")[1].splitlines()
    assert data[0].startswith("Lane,Sample_ID,")
    assert data[1:] == [
        "3,JS1,JS1,,A1,,ATCACG,,ATCACG,JS",
        "3,JS2,JS2,,A2,,CGATGT,,CGATGT,JS",
    ]
    script = (tmp_settings.sbatch_archive_dir / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert f'RUN="{_NVX_RUN}"' in script
    assert "#SBATCH --time=24:00:00" in script


def test_run_local_archive_full_flowcell_no_lane(
    tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path
):
    archive = _make_archive(tmp_path, "run.tar", [1, 2], 2)
    samplesheet = _local_run(tmp_settings, indices_txt, raw_tsv, archive)
    assert "Lane," not in samplesheet


def test_run_explicit_lanes_win(tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    samplesheet = _local_run(tmp_settings, indices_txt, raw_tsv, archive, lanes=[5])
    assert "\n5,JS1," in samplesheet
    assert "\n3,JS1," not in samplesheet


def test_run_records_absolute_archive_path(tmp_settings, indices_txt: Path, raw_tsv, tmp_path):
    archive = _make_archive(tmp_path, "PPMS29_1_251126.tar", [3], 8)
    tmp_settings.resources_dir = indices_txt.parent
    tmp_settings.users_conf_file = None
    with patch.object(DemuxPipeline, "_submit", return_value="42"):
        DemuxPipeline(tmp_settings).run(str(archive), samplesheet_path=raw_tsv)

    from autobcl2fastq.state import StateDB

    record = StateDB(tmp_settings.db_path).get_run("261119_0273_B25C2Y5LT4_3")
    assert record.url == str(archive.resolve())
    assert record.run_name == _NVX_RUN


# ---------------------------------------------------------------------------
# Extracted run folders (e.g. a Biomics URL that expired)
# ---------------------------------------------------------------------------


def test_run_info_from_run_folder(tmp_path: Path):
    run_dir = _make_run_folder(tmp_path, _NVX_RUN, [3], 8)
    info = RunInfo.from_source(str(run_dir))
    assert info.run_name == _NVX_RUN
    assert info.run_hash == "B25C2Y5LT4_3"
    assert info.url == str(run_dir.resolve())


def test_run_info_from_folder_without_runinfo(tmp_path: Path):
    (tmp_path / _NVX_RUN).mkdir()
    with pytest.raises(ValueError, match="no RunInfo.xml"):
        RunInfo.from_source(str(tmp_path / _NVX_RUN))


def test_run_info_from_badly_named_run_folder(tmp_path: Path):
    run_dir = _make_run_folder(tmp_path, "not_a_run", [1], 1)
    with pytest.raises(ValueError, match="Cannot parse run name"):
        RunInfo.from_source(str(run_dir))


def test_run_run_folder_in_runs_used_in_place(
    tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path
):
    runs_dir = Path(tmp_settings.working_dir) / "runs"
    run_dir = _make_run_folder(runs_dir, _NVX_RUN, [3], 8)
    with patch("subprocess.run") as run:
        samplesheet = _local_run(tmp_settings, indices_txt, raw_tsv, run_dir)
    run.assert_not_called()  # nothing downloaded nor extracted
    assert sorted(p.name for p in runs_dir.iterdir()) == [_NVX_RUN]
    assert not (runs_dir / _NVX_RUN).is_symlink()
    assert "\n3,JS1," in samplesheet  # lane still detected
    script = (tmp_settings.sbatch_archive_dir / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert f'RUN="{_NVX_RUN}"' in script


def test_run_run_folder_elsewhere_is_linked(
    tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path
):
    run_dir = _make_run_folder(tmp_path / "elsewhere", _NVX_RUN, [3], 8)
    _local_run(tmp_settings, indices_txt, raw_tsv, run_dir)
    target = Path(tmp_settings.working_dir) / "runs" / _NVX_RUN
    assert target.is_symlink()
    assert target.resolve() == run_dir.resolve()
    # A second run reuses the link
    _local_run(tmp_settings, indices_txt, raw_tsv, run_dir)
    assert target.resolve() == run_dir.resolve()


def test_run_run_folder_refuses_another_folder_in_runs(
    tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path
):
    _make_run_folder(Path(tmp_settings.working_dir) / "runs", _NVX_RUN, [3], 8)
    run_dir = _make_run_folder(tmp_path / "elsewhere", _NVX_RUN, [3], 8)
    with pytest.raises(FileExistsError, match="already exists"):
        _local_run(tmp_settings, indices_txt, raw_tsv, run_dir)


# ---------------------------------------------------------------------------
# bcl2fastq --barcode-mismatches (e.g. N calls in two cycles of the i7 read)
# ---------------------------------------------------------------------------


def test_render_barcode_mismatches_default(tmp_settings, tmp_path: Path):
    bcl2fastq = _step_code(_render_script(tmp_settings, tmp_path), "1")
    assert "--barcode-mismatches" not in bcl2fastq
    assert "--create-fastq-for-index-reads \\\n    --loading-threads 6 \\\n" in bcl2fastq


def test_render_barcode_mismatches(tmp_settings, tmp_path: Path):
    script = _render_script(tmp_settings, tmp_path, barcode_mismatches="2,1")
    bcl2fastq = _step_code(script, "1")
    assert (
        "--create-fastq-for-index-reads \\\n"
        "    --barcode-mismatches 2,1 \\\n"
        "    --loading-threads 6 \\\n"
    ) in bcl2fastq


def test_run_passes_barcode_mismatches(tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path):
    archive = _make_archive(tmp_path, "run.tar", [3], 8)
    _local_run(tmp_settings, indices_txt, raw_tsv, archive, barcode_mismatches="2,1")
    script = (tmp_settings.sbatch_archive_dir / "261119_0273_B25C2Y5LT4_3.sh").read_text()
    assert "    --barcode-mismatches 2,1 \\\n" in script


# ---------------------------------------------------------------------------
# UMI after the i7 index (e.g. NEXTFLEX UDI-UMI: 10-nt i7 + 9-nt UMI)
# ---------------------------------------------------------------------------

_NEXTFLEX = UmiDesign(i7_length=10, i5_length=10, umi_length=9)


def _reads(*cycles: int) -> list[tuple[int, bool]]:
    """``_reads(50, 17, 8, 50)``: read 1, i7 read, i5 read, read 2."""
    return [(c, 0 < i < len(cycles) - 1) for i, c in enumerate(cycles)]


def test_read_cycles(tmp_path: Path):
    (tmp_path / "RunInfo.xml").write_text(
        '<RunInfo Version="6"><Run><Reads>'
        '<Read Number="2" NumCycles="17" IsIndexedRead="Y" IsReverseComplement="N"/>'
        '<Read Number="1" NumCycles="50" IsIndexedRead="N" IsReverseComplement="N"/>'
        '<Read Number="4" NumCycles="50" IsIndexedRead="N" IsReverseComplement="N"/>'
        '<Read Number="3" NumCycles="8" IsIndexedRead="Y" IsReverseComplement="Y"/>'
        "</Reads></Run></RunInfo>"
    )
    assert read_cycles(tmp_path) == _reads(50, 17, 8, 50)
    assert read_cycles(tmp_path / "missing") == []


@pytest.mark.parametrize(
    ("plan", "cycles", "mask", "umi_cycles", "truncated"),
    [
        # 10-nt i7 in 17 cycles: 7 of the 9 UMI bases; the 10-nt i5 is cut to 8
        (IndexPlan(10, 8, _NEXTFLEX), (50, 17, 8, 50), "Y50,I10Y7,I8,Y50", (11, 17), True),
        (IndexPlan(10, 10, _NEXTFLEX), (50, 19, 10, 50), "Y50,I10Y9,I10,Y50", (11, 19), False),
        (
            IndexPlan(10, 10, _NEXTFLEX),
            (51, 21, 12, 51),
            "Y51,I10Y9n2,I10n2,Y51",
            (11, 19),
            False,
        ),
        # 8-nt i7 + 9-nt UMI in 17 cycles
        (IndexPlan(8, 8, UmiDesign(8, 8, 9)), (50, 17, 8, 50), "Y50,I8Y9,I8,Y50", (9, 17), False),
        # Demultiplexed on fewer i7 bases than the kit's (other indices in the run)
        (
            IndexPlan(8, 8, _NEXTFLEX, ("AB1",)),
            (50, 17, 8, 50),
            "Y50,I8n2Y7,I8,Y50",
            (11, 17),
            True,
        ),
    ],
)
def test_umi_layout(plan, cycles, mask, umi_cycles, truncated):
    layout = umi_layout(_reads(*cycles), plan)
    assert bases_mask(_reads(*cycles), plan) == mask
    assert (layout.umi_start, layout.umi_end) == umi_cycles
    assert layout.truncated is truncated
    assert layout.plain_samples == plan.plain_samples


@pytest.mark.parametrize(
    ("plan", "cycles", "mask"),
    [
        # Index reads longer than the indices: the extra cycles are ignored
        (IndexPlan(8, 8), (50, 17, 8, 50), "Y50,I8n9,I8,Y50"),
        (IndexPlan(8, 8), (51, 10, 10, 51), "Y51,I8n2,I8n2,Y51"),
        # A UMI kit read with too few i7 cycles for its UMI
        (IndexPlan(8, 8, _NEXTFLEX), (50, 8, 8, 50), None),
        # Indices as long as their reads: bcl2fastq's own mask
        (IndexPlan(8, 8), (50, 8, 8, 50), None),
        (IndexPlan(10, 10, _NEXTFLEX), (50, 10, 10, 50), None),
        (IndexPlan(None, None), (50, 8, 8, 50), None),
    ],
)
def test_bases_mask_without_umi(plan, cycles, mask):
    assert bases_mask(_reads(*cycles), plan) == mask


def test_umi_layout_without_umi_cycles():
    assert umi_layout(_reads(50, 10, 10, 50), IndexPlan(10, 10, _NEXTFLEX)) is None
    assert umi_layout(_reads(50, 8, 8, 50), IndexPlan(8, 8, _NEXTFLEX)) is None
    assert umi_layout([(50, False)], IndexPlan(None, None, _NEXTFLEX)) is None
    assert umi_layout(_reads(50, 17, 8, 50), IndexPlan(8, 8)) is None  # no UMI kit


_UMI_RUN = "261210_VH00537_0301_AAHTEST5M5"


def _umi_run(tmp_settings, indices_txt: Path, tsv: Path, tmp_path: Path, cycles) -> tuple[str, str]:
    """Dry-run an extracted run folder with these cycles; return (samplesheet, script)."""
    run_dir = _make_run_folder(tmp_path / "src", _UMI_RUN, [1], 1, _reads(*cycles))
    tmp_settings.resources_dir = indices_txt.parent
    tmp_settings.users_conf_file = None
    DemuxPipeline(tmp_settings).run(str(run_dir), samplesheet_path=tsv, dry_run=True)
    run_id = "261210_0301_AAHTEST5M5"
    return (
        (tmp_settings.samplesheets_dir / f"SampleSheet_{run_id}.csv").read_text(),
        (tmp_settings.sbatch_archive_dir / f"{run_id}.sh").read_text(),
    )


def test_run_umi_17_8(tmp_settings, indices_txt: Path, umi_tsv: Path, tmp_path, caplog):
    """50/17/8/50 with a 10-nt i7 + 9-nt UMI kit: I10Y7, and warnings about the cut UMI."""
    with caplog.at_level("WARNING"):
        samplesheet, script = _umi_run(
            tmp_settings, indices_txt, umi_tsv, tmp_path, (50, 17, 8, 50)
        )
    assert samplesheet.endswith(
        "JS101,JS101,,UDIUMI0001,,TAACTTGGTC,,GTCGTGAA,JS\n"
        "JS102,JS102,,UDIUMI0002,,ATAAGCGGAG,,CTGTTCTA,JS\n"
    )
    bcl2fastq = _step_code(script, "1")
    assert (
        "--create-fastq-for-index-reads \\\n"
        "    --use-bases-mask Y50,I10Y7,I8,Y50 \\\n"
        "    --mask-short-adapter-reads 0 \\\n"
    ) in bcl2fastq
    assert "only 7 of the 9 UMI bases. Sequence 19 i7 cycles" in caplog.text
    assert "UMIs: 7 nt (i7 read cycles 11-17)" in script
    assert "WARNING: the adapters carry a 9-nt UMI but the i7 read only covers 7" in script
    assert "fix_read_names" in _step_code(script, "2b")


def test_run_umi_19_10(tmp_settings, indices_txt: Path, umi_tsv: Path, tmp_path):
    samplesheet, script = _umi_run(tmp_settings, indices_txt, umi_tsv, tmp_path, (50, 19, 10, 50))
    assert "JS101,JS101,,UDIUMI0001,,TAACTTGGTC,,GTCGTGAATC,JS\n" in samplesheet
    assert "    --use-bases-mask Y50,I10Y9,I10,Y50 \\\n" in script
    assert "UMIs: 9 nt (i7 read cycles 11-19)" in script
    assert "only covers" not in script


def test_run_umi_kit_without_umi_cycles(tmp_settings, indices_txt, umi_tsv, tmp_path, caplog):
    with caplog.at_level("WARNING"):
        samplesheet, script = _umi_run(
            tmp_settings, indices_txt, umi_tsv, tmp_path, (50, 10, 10, 50)
        )
    assert "the i7 read stops after 10 cycles: no UMI to read" in caplog.text
    assert "JS101,JS101,,UDIUMI0001,,TAACTTGGTC,,GTCGTGAATC,JS\n" in samplesheet
    assert "--use-bases-mask" not in script
    assert "fix_read_names" not in script


def test_run_without_umi_kit(tmp_settings, indices_txt: Path, raw_tsv: Path, tmp_path):
    """Plain (6-nt) indices on a 50/17/8/50 run: the extra index cycles are masked."""
    samplesheet, script = _umi_run(tmp_settings, indices_txt, raw_tsv, tmp_path, (50, 17, 8, 50))
    assert "JS1,JS1,,A1,,ATCACG,,ATCACG,JS\n" in samplesheet
    assert "    --use-bases-mask Y50,I6n11,I6n2,Y50 \\\n" in script
    for umi_only in (
        "--mask-short-adapter-reads",
        "fix_read_names",
        "UMI.fq.gz/",
    ):
        assert umi_only not in script


_LAYOUT_17_8 = umi_layout(_reads(50, 17, 8, 50), IndexPlan(10, 8, _NEXTFLEX))


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_rename_step_umi(tmp_settings, tmp_path: Path):
    """bcl2fastq writes the UMI as R2 and read 2 as R3."""
    content = _render_script(tmp_settings, tmp_path, umi=_LAYOUT_17_8)
    run_dir = Path(tmp_settings.working_dir) / "fastq" / "230516_116_AATEST123"
    (run_dir / "JS").mkdir(parents=True)
    for read in ("R1", "R2", "R3", "I1", "I2"):
        (run_dir / "JS" / f"JS101_S1_{read}_001.fastq.gz").touch()
        (run_dir / f"Undetermined_S0_{read}_001.fastq.gz").touch()
    (run_dir / "JS" / "JS205_S105_R3_001.fastq.gz").touch()

    _run_step(_step_code(content, "2"), Path(tmp_settings.working_dir), "230516_116_AATEST123")

    found = sorted(str(p.relative_to(run_dir)) for p in run_dir.rglob("*.fq.gz"))
    assert found == [
        "JS/JS101_nxq_I1.fq.gz",
        "JS/JS101_nxq_I2.fq.gz",
        "JS/JS101_nxq_R1.fq.gz",
        "JS/JS101_nxq_R2.fq.gz",
        "JS/JS101_nxq_UMI.fq.gz",
        "JS/JS205_nxq_R2.fq.gz",
        "Undetermined_nxq_I1.fq.gz",
        "Undetermined_nxq_I2.fq.gz",
        "Undetermined_nxq_R1.fq.gz",
        "Undetermined_nxq_R2.fq.gz",
        "Undetermined_nxq_UMI.fq.gz",
    ]
    # Each file came from the right bcl2fastq read
    assert not list(run_dir.rglob("*.fastq.gz"))


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_rename_step_more_than_99_samples(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path)
    run_dir = Path(tmp_settings.working_dir) / "fastq" / "230516_116_AATEST123"
    (run_dir / "SB").mkdir(parents=True)
    (run_dir / "SB" / "SB120_S100_R1_001.fastq.gz").touch()
    (run_dir / "SB" / "SB121_S7_I2_001.fastq.gz").touch()

    _run_step(_step_code(content, "2"), Path(tmp_settings.working_dir), "230516_116_AATEST123")

    found = sorted(p.name for p in run_dir.rglob("*.fq.gz"))
    assert found == ["SB120_nxq_R1.fq.gz", "SB121_nxq_I2.fq.gz"]


def _write_records(path: Path, records: list[tuple[str, int, str]]) -> None:
    """Write (read name, read number, sequence) records, bcl2fastq style."""
    with gzip.open(path, "wt") as fh:
        for name, read_nb, seq in records:
            fh.write(f"@{name} {read_nb}:N:0:TAACTTGGTC+GTCGTGAA\n{seq}\n+\n{'F' * len(seq)}\n")


_READ_NAMES = ["VH00537:301:AAHTEST5M5:1:1101:10:20", "VH00537:301:AAHTEST5M5:1:1101:30:40"]
_UMIS = ["GATTACA", "CCCGGGA"]


def _write_umi_sample(prefix: Path, umi_names: list[str] = _READ_NAMES) -> None:
    """The R1/UMI/R2 files of one sample after the rename step (R2 was bcl2fastq's R3)."""
    _write_records(Path(f"{prefix}_R1.fq.gz"), [(n, 1, "ACGTACGT") for n in _READ_NAMES])
    _write_records(
        Path(f"{prefix}_UMI.fq.gz"), [(n, 2, u) for n, u in zip(umi_names, _UMIS, strict=True)]
    )
    _write_records(Path(f"{prefix}_R2.fq.gz"), [(n, 3, "TTTTCCCC") for n in _READ_NAMES])


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_read_names_step(tmp_settings, tmp_path: Path):
    content = _render_script(tmp_settings, tmp_path, umi=_LAYOUT_17_8)
    run_id = "230516_116_AATEST123"
    run_dir = Path(tmp_settings.working_dir) / "fastq" / run_id
    (run_dir / "JS").mkdir(parents=True)
    prefixes = [run_dir / "JS" / "JS101_nxq", run_dir / "Undetermined_nxq"]
    for prefix in prefixes:
        _write_umi_sample(prefix)
    umi_before = Path(f"{prefixes[0]}_UMI.fq.gz").read_bytes()

    _run_step(_step_code(content, "2b"), Path(tmp_settings.working_dir), run_id)

    for prefix in prefixes:
        for nb, seq in ((1, "ACGTACGT"), (2, "TTTTCCCC")):
            with gzip.open(f"{prefix}_R{nb}.fq.gz", "rt") as fh:
                assert fh.read() == "".join(
                    f"@{name}_{umi} {nb}:N:0:TAACTTGGTC+GTCGTGAA\n{seq}\n+\nFFFFFFFF\n"
                    for name, umi in zip(_READ_NAMES, _UMIS, strict=True)
                )
    assert Path(f"{prefixes[0]}_UMI.fq.gz").read_bytes() == umi_before
    assert not list(run_dir.rglob("*.tmp"))


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_read_names_step_checks_umi_reads(tmp_settings, tmp_path: Path):
    """UMI and read files out of step fail the job, leaving the reads untouched."""
    content = _render_script(tmp_settings, tmp_path, umi=_LAYOUT_17_8)
    run_id = "230516_116_AATEST123"
    run_dir = Path(tmp_settings.working_dir) / "fastq" / run_id
    run_dir.mkdir(parents=True)
    _write_umi_sample(run_dir / "JS101_nxq", umi_names=_READ_NAMES[::-1])
    r1_before = (run_dir / "JS101_nxq_R1.fq.gz").read_bytes()

    with pytest.raises(subprocess.CalledProcessError):
        _run_step(_step_code(content, "2b"), Path(tmp_settings.working_dir), run_id)
    assert (run_dir / "JS101_nxq_R1.fq.gz").read_bytes() == r1_before


# ---------------------------------------------------------------------------
# Runs mixing UMI and non-UMI libraries
# ---------------------------------------------------------------------------


def test_run_mixed_umi_and_plain(tmp_settings, indices_txt: Path, mixed_tsv: Path, tmp_path):
    """One mask for all: the 8-nt i7 is padded to 10 nt, AB1's UMI read is dropped."""
    samplesheet, script = _umi_run(tmp_settings, indices_txt, mixed_tsv, tmp_path, (50, 17, 8, 50))
    assert samplesheet.endswith(
        "JS101,JS101,,UDIUMI0001,,TAACTTGGTC,,GTCGTGAA,JS\n"
        "AB1,AB1,,D501D701,,ATTACTCGAT,,AGGCTATA,AB\n"
        "JS102,JS102,,UDIUMI0002,,ATAAGCGGAG,,CTGTTCTA,JS\n"
    )
    assert "    --use-bases-mask Y50,I10Y7,I8,Y50 \\\n" in script
    assert 'PLAIN_SAMPLES=" AB1 "\n' in _step_code(script, "2")
    assert "#   samples_no_umi    = AB1\n" in script
    assert "Samples without UMI (read names unchanged): AB1." in script


def _write_bcl2fastq_reads(prefix: Path, umi_read: list[str]) -> None:
    """bcl2fastq output of a 50/17/8/50 UMI run: R1, R2 (i7 read cycles 11-17), R3, I1, I2."""
    prefix.parent.mkdir(parents=True, exist_ok=True)
    reads = {"R1": ["ACGTACGT"] * 2, "R2": umi_read, "R3": ["TTTTCCCC"] * 2}
    reads |= {"I1": ["TAACTTGGTC"] * 2, "I2": ["GTCGTGAA"] * 2}
    for nb, (read, seqs) in enumerate(reads.items(), start=1):
        _write_records(
            Path(f"{prefix}_{read}_001.fastq.gz"),
            [
                (name, nb if nb <= 3 else nb - 3, seq)
                for name, seq in zip(_READ_NAMES, seqs, strict=True)
            ],
        )


def _fastq_records(path: Path) -> list[tuple[str, str]]:
    """(header, sequence) of each record."""
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    return list(zip(lines[0::4], lines[1::4], strict=True))


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_mixed_run_steps(tmp_settings, tmp_path: Path):
    """UMI samples get the UMI in their read names; AB1 only loses its adapter 'UMI' read."""
    layout = umi_layout(_reads(50, 17, 8, 50), IndexPlan(10, 8, _NEXTFLEX, ("AB1",)))
    content = _render_script(tmp_settings, tmp_path, umi=layout)
    run_id = "230516_116_AATEST123"
    run_dir = Path(tmp_settings.working_dir) / "fastq" / run_id
    _write_bcl2fastq_reads(run_dir / "JS" / "JS101_S1", _UMIS)
    _write_bcl2fastq_reads(run_dir / "AB" / "AB1_S2", ["CTCGTAT"] * 2)  # P7 adapter, no UMI
    _write_bcl2fastq_reads(run_dir / "Undetermined_S0", _UMIS)

    code = _step_code(content, "2") + _step_code(content, "2b")
    _run_step(code, Path(tmp_settings.working_dir), run_id)

    found = sorted(str(p.relative_to(run_dir)) for p in run_dir.rglob("*.fq.gz"))
    assert [f for f in found if f.startswith("AB/")] == [
        "AB/AB1_nxq_I1.fq.gz",
        "AB/AB1_nxq_I2.fq.gz",
        "AB/AB1_nxq_R1.fq.gz",
        "AB/AB1_nxq_R2.fq.gz",
    ]
    assert "JS/JS101_nxq_UMI.fq.gz" in found
    assert "Undetermined_nxq_UMI.fq.gz" in found
    for prefix in ("JS/JS101_nxq", "Undetermined_nxq"):
        for nb, seq in ((1, "ACGTACGT"), (2, "TTTTCCCC")):
            assert _fastq_records(run_dir / f"{prefix}_R{nb}.fq.gz") == [
                (f"@{name}_{umi} {nb}:N:0:TAACTTGGTC+GTCGTGAA", seq)
                for name, umi in zip(_READ_NAMES, _UMIS, strict=True)
            ]
    # AB1: same read names; read 2 (bcl2fastq's R3) numbered 2
    for nb, seq in ((1, "ACGTACGT"), (2, "TTTTCCCC")):
        assert _fastq_records(run_dir / f"AB/AB1_nxq_R{nb}.fq.gz") == [
            (f"@{name} {nb}:N:0:TAACTTGGTC+GTCGTGAA", seq) for name in _READ_NAMES
        ]

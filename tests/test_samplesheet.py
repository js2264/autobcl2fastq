"""Tests for autobcl2fastq.samplesheet."""

from __future__ import annotations

from pathlib import Path

import pytest

from autobcl2fastq.pipeline import RunInfo
from autobcl2fastq.samplesheet import (
    IndexPlan,
    SamplesheetManager,
    UmiDesign,
    _project_from_sample,
    split_umi,
)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_manager(tmp_settings, indices_file: Path) -> SamplesheetManager:
    """Return a SamplesheetManager whose resolved_resources_dir contains the given indices.txt."""
    resources_dir = indices_file.parent
    tmp_settings.resources_dir = resources_dir
    # Ensure samplesheets directories exist
    tmp_settings.samplesheets_dir.mkdir(parents=True, exist_ok=True)
    tmp_settings.samplesheets_raw_dir.mkdir(parents=True, exist_ok=True)
    return SamplesheetManager(tmp_settings)


def _run_info(run_hash: str = "AATEST123") -> RunInfo:
    return RunInfo.from_url(
        f"https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_{run_hash}__timestamp.tar"
    )


# ---------------------------------------------------------------------------
# _project_from_sample
# ---------------------------------------------------------------------------


def test_project_from_sample_basic():
    assert _project_from_sample("rsgA1") == "rsgA"


def test_project_from_sample_no_digits():
    assert _project_from_sample("proj") == "proj"


def test_project_from_sample_leading_digit():
    # First character is a digit → match is empty → return full name
    result = _project_from_sample("1test")
    assert result == "1test"


# ---------------------------------------------------------------------------
# RunInfo.from_url
# ---------------------------------------------------------------------------


def test_run_info_from_url():
    url = "https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AACLHW3M5__Wed_May_17.tar"
    info = RunInfo.from_url(url)
    assert info.run_name == "230516_VH00537_116_AACLHW3M5"
    assert info.run_date == "230516"
    assert info.seq_id == "VH00537"
    assert info.run_nb == "116"
    assert info.run_hash == "AACLHW3M5"
    assert info.run_id == "230516_116_AACLHW3M5"


def test_run_info_invalid_url():
    with pytest.raises(ValueError, match="Cannot parse"):
        RunInfo.from_url("https://dl.pasteur.fr/fop/bad_name.tar")


# ---------------------------------------------------------------------------
# SamplesheetManager._load_raw_tsv
# ---------------------------------------------------------------------------


def test_load_raw_tsv(raw_tsv: Path):
    rows = SamplesheetManager._load_raw_tsv(raw_tsv)
    assert rows == [("JS1", "A1"), ("JS2", "A2")]


def test_load_raw_tsv_skips_blank(tmp_path: Path):
    p = tmp_path / "sheet.tsv"
    p.write_text("JS1\tA1\n\t\nJS2\tA2\n")
    rows = SamplesheetManager._load_raw_tsv(p)
    assert len(rows) == 2


# ---------------------------------------------------------------------------
# SamplesheetManager.validate_rows
# ---------------------------------------------------------------------------


def test_validate_rows_ok(tmp_settings, indices_txt: Path, raw_tsv: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    indices = manager._load_indices()
    rows = manager._load_raw_tsv(raw_tsv)
    errors = manager.validate_rows(rows, indices, "AATEST123")
    # users.conf not present → skipped; barcodes valid → no errors
    assert errors == []


def test_validate_rows_unknown_barcode(tmp_settings, indices_txt: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    indices = manager._load_indices()
    rows = [("sampleX", "ZZZZ")]  # barcode not in indices.txt
    errors = manager.validate_rows(rows, indices, "AATEST123")
    assert any("ZZZZ" in e for e in errors)


def test_validate_rows_duplicate_barcode(tmp_settings, indices_txt: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    indices = manager._load_indices()
    # Two samples pointing to the same barcode well → same i7/i5 → duplicate
    rows = [("JS1", "A1"), ("JS2", "A1")]
    errors = manager.validate_rows(rows, indices, "AATEST123")
    assert any("Duplicate" in e for e in errors)


# ---------------------------------------------------------------------------
# SamplesheetManager.fix (write Illumina CSV)
# ---------------------------------------------------------------------------


def test_fix_writes_illumina_csv(tmp_settings, indices_txt: Path, raw_tsv: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    run_info = _run_info()
    # Copy raw TSV to expected location
    dest = tmp_settings.samplesheets_raw_dir / "rsgsheet_AATEST123.tsv"
    dest.write_text(raw_tsv.read_text())

    csv_path = manager.fix(dest, run_info)
    assert csv_path.exists()
    content = csv_path.read_text()
    assert "[Header]" in content
    assert "[Data]" in content
    assert "JS1" in content
    assert "ATCACG" in content  # i7 for A1


def test_fix_raises_on_unknown_barcode(tmp_settings, indices_txt: Path, tmp_path: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    bad_tsv = tmp_path / "bad.tsv"
    bad_tsv.write_text("sampleX\tZZZZ\n")
    run_info = _run_info()
    with pytest.raises(ValueError, match="validation failed"):
        manager.fix(bad_tsv, run_info)


def test_fix_writes_lane_column(tmp_settings, indices_txt: Path, raw_tsv: Path):
    """With lanes, every sample is listed once per lane behind a Lane column."""
    manager = _make_manager(tmp_settings, indices_txt)
    tmp_settings.users_conf_file = None
    content = manager.fix(raw_tsv, _run_info(), lanes=(3, 5)).read_text()
    data = content.split("[Data]\n")[1].splitlines()
    assert data[0] == (
        "Lane,Sample_ID,Sample_Name,Sample_Plate,Sample_Well,"
        "I7_Index_ID,index,I5_Index_ID,index2,Sample_Project"
    )
    assert [line.split(",")[:2] for line in data[1:]] == [
        ["3", "JS1"],
        ["3", "JS2"],
        ["5", "JS1"],
        ["5", "JS2"],
    ]


# ---------------------------------------------------------------------------
# UMI kits (UMI after the i7 index, written as trailing Ns in indices.txt)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("i7", "expected"),
    [
        ("TAACTTGGTCNNNNNNNNN", ("TAACTTGGTC", 9)),
        ("ACGTACGTNNNNNNNNN", ("ACGTACGT", 9)),
        ("ATTACTCG", ("ATTACTCG", 0)),
        ("", ("", 0)),
    ],
)
def test_split_umi(i7: str, expected: tuple[str, int]):
    assert split_umi(i7) == expected


def _data_rows(csv_path: Path) -> list[list[str]]:
    return [line.split(",") for line in csv_path.read_text().split("[Data]\n")[1].splitlines()[1:]]


def test_fix_umi_indices_without_cycles(tmp_settings, indices_txt: Path, umi_tsv: Path):
    """The UMI is never written: only the 10-nt i7 index goes to the samplesheet."""
    manager = _make_manager(tmp_settings, indices_txt)
    tmp_settings.users_conf_file = None
    rows = _data_rows(manager.fix(umi_tsv, _run_info()))
    assert [(r[0], r[5], r[7]) for r in rows] == [
        ("JS101", "TAACTTGGTC", "GTCGTGAATC"),
        ("JS102", "ATAAGCGGAG", "CTGTTCTACG"),
    ]


def test_fix_cuts_indices_to_index_cycles(tmp_settings, indices_txt: Path, umi_tsv: Path):
    """50/17/8/50: the 10-nt i7 fits in 17 cycles, the 10-nt i5 is read in 8."""
    manager = _make_manager(tmp_settings, indices_txt)
    tmp_settings.users_conf_file = None
    rows = _data_rows(manager.fix(umi_tsv, _run_info(), index_cycles=[17, 8]))
    assert [(r[5], r[7]) for r in rows] == [("TAACTTGGTC", "GTCGTGAA"), ("ATAAGCGGAG", "CTGTTCTA")]
    # An i7 read shorter than the index cuts it too
    rows = _data_rows(manager.fix(umi_tsv, _run_info(), index_cycles=[8, 8]))
    assert [(r[5], r[7]) for r in rows] == [("TAACTTGG", "GTCGTGAA"), ("ATAAGCGG", "CTGTTCTA")]


def test_fix_index_cycles_keep_shorter_indices(tmp_settings, indices_txt: Path, raw_tsv: Path):
    """Indices already shorter than their reads are left as they are (6-nt in 8 cycles)."""
    manager = _make_manager(tmp_settings, indices_txt)
    tmp_settings.users_conf_file = None
    before = manager.fix(raw_tsv, _run_info()).read_text()
    assert manager.fix(raw_tsv, _run_info(), index_cycles=[8, 8]).read_text() == before
    # A run without i5 read keeps its index2
    assert manager.fix(raw_tsv, _run_info(), index_cycles=[8]).read_text() == before


_NEXTFLEX = UmiDesign(i7_length=10, i5_length=10, umi_length=9)


def test_index_plan(tmp_settings, indices_txt: Path, umi_tsv, mixed_tsv, raw_tsv):
    manager = _make_manager(tmp_settings, indices_txt)
    assert manager.index_plan(umi_tsv, [17, 8]) == IndexPlan(10, 8, _NEXTFLEX)
    assert manager.index_plan(umi_tsv, [19, 10]) == IndexPlan(10, 10, _NEXTFLEX)
    assert manager.index_plan(umi_tsv) == IndexPlan(None, None, _NEXTFLEX)
    # Samples without UMI listed; their 8-nt i7 padded to the kit's 10 nt
    assert manager.index_plan(mixed_tsv, [17, 8]) == IndexPlan(10, 8, _NEXTFLEX, ("AB1",))
    assert manager.index_plan(raw_tsv, [17, 8]) == IndexPlan(6, 6)


def test_fix_mixed_umi_and_plain_indices(tmp_settings, indices_txt: Path, mixed_tsv: Path):
    """17/8: 8-nt i7 padded with the P7 bases read after it (AT), 10-nt i5 cut to 8."""
    manager = _make_manager(tmp_settings, indices_txt)
    tmp_settings.users_conf_file = None
    rows = _data_rows(manager.fix(mixed_tsv, _run_info(), index_cycles=[17, 8]))
    assert [(r[0], r[5], r[7]) for r in rows] == [
        ("JS101", "TAACTTGGTC", "GTCGTGAA"),
        ("AB1", "ATTACTCGAT", "AGGCTATA"),
        ("JS102", "ATAAGCGGAG", "CTGTTCTA"),
    ]
    # 19/10: the 8-nt i5 is padded too, with the P5 bases read after it (GT)
    rows = _data_rows(manager.fix(mixed_tsv, _run_info(), index_cycles=[19, 10]))
    assert [(r[5], r[7]) for r in rows] == [
        ("TAACTTGGTC", "GTCGTGAATC"),
        ("ATTACTCGAT", "AGGCTATAGT"),
        ("ATAAGCGGAG", "CTGTTCTACG"),
    ]


def test_validate_rows_accepts_umi_and_plain_indices(tmp_settings, indices_txt, mixed_tsv):
    manager = _make_manager(tmp_settings, indices_txt)
    rows = manager._load_raw_tsv(mixed_tsv)
    assert manager.validate_rows(rows, manager._load_indices(), "AATEST123") == []


def test_validate_rows_rejects_two_umi_kits(tmp_settings, indices_txt: Path):
    """The UMI must sit at the same cycles for all UMI samples."""
    manager = _make_manager(tmp_settings, indices_txt)
    rows = [("JS101", "UDIUMI0001"), ("JS102", "UDIUMI0002"), ("JS1", "UMI8")]
    errors = manager.validate_rows(rows, manager._load_indices(), "AATEST123")
    assert errors == [
        "UMI kits with different layouts cannot be demultiplexed together: "
        "i7 10 nt + 9-nt UMI, i5 10 nt (JS101, JS102); i7 8 nt + 9-nt UMI, i5 8 nt (JS1)"
    ]


def test_validate_rows_accepts_one_umi_kit(tmp_settings, indices_txt: Path, umi_tsv: Path):
    manager = _make_manager(tmp_settings, indices_txt)
    rows = manager._load_raw_tsv(umi_tsv)
    assert manager.validate_rows(rows, manager._load_indices(), "AATEST123") == []

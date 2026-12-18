"""Shared pytest fixtures for autobcl2fastq tests."""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from autobcl2fastq.config import Settings


@pytest.fixture()
def tmp_settings(tmp_path: Path) -> Settings:
    """Return a Settings instance pointing at tmp_path for all directories."""
    return Settings(
        config_dir=tmp_path / "config",
        data_dir=tmp_path / "data",
        state_dir=tmp_path / "state",
        working_dir=str(tmp_path / "work"),
        ssh_hostname="sftpcampus",
        reads_dir="/pasteur/reads/",
    )


@pytest.fixture()
def indices_txt(tmp_path: Path) -> Path:
    """Create a minimal indices.txt file for testing."""
    content = textwrap.dedent("""\
        barcode_well\ti7_sequence\ti5_sequence
        A1\tATCACG\tATCACG
        A2\tCGATGT\tCGATGT
        A3\tTTAGGC\tTTAGGC
        D501\tTAAGGC\tTATCCT
        D502\tCGTACT\tATAGAG
        D501D701\tATTACTCG\tAGGCTATA
        UDIUMI0001\tTAACTTGGTCNNNNNNNNN\tGTCGTGAATC
        UDIUMI0002\tATAAGCGGAGNNNNNNNNN\tCTGTTCTACG
        UMI8\tACGTACGTNNNNNNNNN\tTTGGCCAA
    """)
    p = tmp_path / "indices.txt"
    p.write_text(content)
    return p


@pytest.fixture()
def umi_tsv(tmp_path: Path) -> Path:
    """Raw RSG samplesheet TSV using NEXTFLEX UDI-UMI indices (10-nt i7 + 9-nt UMI)."""
    p = tmp_path / "rsgsheet_umi.tsv"
    p.write_text("JS101\tUDIUMI0001\nJS102\tUDIUMI0002\n")
    return p


@pytest.fixture()
def raw_tsv(tmp_path: Path) -> Path:
    """Create a minimal raw RSG samplesheet TSV for testing."""
    content = "JS1\tA1\nJS2\tA2\n"
    p = tmp_path / "rsgsheet_AATEST123.tsv"
    p.write_text(content)
    return p


@pytest.fixture()
def mixed_tsv(tmp_path: Path) -> Path:
    """Raw RSG samplesheet TSV mixing UMI (NEXTFLEX UDI-UMI) and 8-nt plain indices."""
    p = tmp_path / "rsgsheet_mixed.tsv"
    p.write_text("JS101\tUDIUMI0001\nAB1\tD501D701\nJS102\tUDIUMI0002\n")
    return p

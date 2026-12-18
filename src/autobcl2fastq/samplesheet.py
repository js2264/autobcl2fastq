"""Samplesheet fetch, conversion and validation.

Replaces the two bash-era helpers:
  - ``bin/check_samplesheets.py``  (SharePoint download + XLSX→TSV)
  - the ``fix_local_samplesheet()`` function in ``autobcl2fastq_biomics.sh``
    (TSV + indices.txt → Illumina CSV)

The public interface is :class:`SamplesheetManager`, whose
:meth:`~SamplesheetManager.fetch_and_fix` method handles the end-to-end flow.
"""

from __future__ import annotations

import configparser
import csv
import logging
import re
from collections.abc import Sequence
from dataclasses import dataclass
from io import StringIO
from pathlib import Path

import pandas as pd

from .config import Settings

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# UMI kits
# ---------------------------------------------------------------------------

# An i7 written as index + UMI, as in vendor tables (e.g. NEXTFLEX UDI-UMI
# ``TAACTTGGTCNNNNNNNNN``): the i7 read sees the index, then the UMI.
_I7_UMI = re.compile(r"([ACGT]+)(N+)")


def split_umi(i7: str) -> tuple[str, int]:
    """Split an indices.txt i7 into (index, UMI length): ``TAACTTGGTCNNNNNNNNN`` →
    ``("TAACTTGGTC", 9)``; an i7 without trailing Ns has no UMI (length 0)."""
    m = _I7_UMI.fullmatch(i7)
    return (m.group(1), len(m.group(2))) if m else (i7, 0)


@dataclass(frozen=True)
class UmiDesign:
    """Index layout of a UMI kit: the UMI follows the i7 index in the i7 read."""

    i7_length: int
    i5_length: int
    umi_length: int

    def __str__(self) -> str:
        return f"i7 {self.i7_length} nt + {self.umi_length}-nt UMI, i5 {self.i5_length} nt"


def _index_designs(
    rows: list[tuple[str, str]], indices: dict[str, tuple[str, str]]
) -> dict[UmiDesign | None, list[str]]:
    """Group the samples by index layout (``None``: no UMI)."""
    designs: dict[UmiDesign | None, list[str]] = {}
    for sample_id, barcode_well in rows:
        if barcode_well in indices:
            i7, i5 = indices[barcode_well]
            index, umi = split_umi(i7)
            design = UmiDesign(len(index), len(i5), umi) if umi else None
            designs.setdefault(design, []).append(sample_id)
    return designs


# ---------------------------------------------------------------------------
# Fitting indices of different lengths to the index reads
# ---------------------------------------------------------------------------

# Bases read after an index that is shorter than its index read: the P7
# adapter after an i7 without UMI, the P5 adapter after an i5 (reverse-complement
# workflow: NextSeq 1000/2000, NovaSeq X, as for the i5 orientation of indices.txt).
# Padded with them (AT / GT), an 8-nt index shares a 10-cycle read with 10-nt ones.
_AFTER_I7 = "ATCTCGTATGCCGTCTTCTGCTTG"
_AFTER_I5 = "GTGTAGATCTCGGTGGTCGCCGTATCATT"


@dataclass(frozen=True)
class IndexPlan:
    """How the samplesheet indices fit the run's index reads."""

    # Every i7 / i5 is cut, or padded with the adapter bases read after it, to
    # this length. None: unknown index cycles, indices left as they are.
    i7_length: int | None
    i5_length: int | None
    # UMI kit of the run, and the samples whose indices carry no UMI
    umi: UmiDesign | None = None
    plain_samples: tuple[str, ...] = ()


def _index_plan(
    rows: list[tuple[str, str]],
    indices: dict[str, tuple[str, str]],
    index_cycles: Sequence[int] = (),
) -> IndexPlan:
    """Demultiplex on the longest index that every sample can fill in the cycles read.

    Shorter indices are padded with the adapter bases the sequencer reads after
    them; a UMI kit's i7 is never padded (its UMI follows), so it caps the i7 length.
    """
    designs = _index_designs(rows, indices)
    umi = next((design for design in designs if design), None)
    pairs = [indices[well] for _, well in rows if well in indices]
    i7_cycles, i5_cycles = (*index_cycles, None, None)[:2]
    i7_length = i5_length = None
    if i7_cycles and pairs:
        longest = max(len(split_umi(i7)[0]) for i7, _ in pairs)
        i7_length = min(i7_cycles, longest, umi.i7_length if umi else longest)
    if i5_cycles and pairs:
        i5_length = min(i5_cycles, max(len(i5) for _, i5 in pairs))
    plain = tuple(designs.get(None, [])) if umi else ()
    return IndexPlan(i7_length, i5_length, umi, plain)


def _fit(index: str, length: int | None, after: str) -> str:
    """Cut ``index`` to ``length``, or pad it with the bases read after it."""
    return index if length is None or not index else (index + after)[:length]


# ---------------------------------------------------------------------------
# SamplesheetManager
# ---------------------------------------------------------------------------


class SamplesheetManager:
    """Download, convert and validate RSG samplesheets."""

    def __init__(self, settings: Settings):
        self.settings = settings

    # ---------------------------------------------------------------- public

    def fetch_and_fix(self, run_info, lanes: Sequence[int] = ()) -> Path:
        """Full flow: fetch raw TSV (SharePoint or local) → fixed Illumina CSV.

        Returns the path to the final Illumina CSV file.
        """
        return self.fix(self.fetch_raw(run_info), run_info, lanes=lanes)

    def fetch_raw(self, run_info) -> Path:  # RunInfo not imported to avoid circular import
        """Return the raw TSV for this run (SharePoint first, then local).

        Raises :exc:`FileNotFoundError` if neither has it.
        """
        raw_tsv = self._fetch_raw(run_info.run_hash)
        if raw_tsv is None:
            raise FileNotFoundError(
                f"No samplesheet found for run hash {run_info.run_hash!r}. "
                "Upload the RSG sheet to SharePoint or place it at: "
                f"{self.settings.samplesheets_raw_dir}/rsgsheet_{run_info.run_hash}.tsv"
            )
        return raw_tsv

    def fetch_from_sharepoint(self, run_hash: str) -> Path | None:
        """Download ``rsgsheet_{run_hash}.xlsx`` from SharePoint → local TSV.

        Returns the local TSV path, or *None* if not found or if the
        optional ``rsgutils.sharepoint`` dependency is absent.
        """
        try:
            from rsgutils.sharepoint import DeviceFlowSharePointClient
        except ImportError:
            log.warning("rsgutils.sharepoint not available — cannot fetch from SharePoint.")
            return None

        settings = self.settings
        log.info("Fetching rsgsheet_%s.xlsx from SharePoint", run_hash)
        client = DeviceFlowSharePointClient(settings.sharepoint_url)
        target_name = f"rsgsheet_{run_hash}.xlsx"
        out_dir = settings.samplesheets_raw_dir
        out_dir.mkdir(parents=True, exist_ok=True)

        try:
            import tempfile

            with tempfile.NamedTemporaryFile(suffix=".xlsx", delete=False) as tmp:
                tmp_path = Path(tmp.name)

            client.download_file(
                f"{settings.sharepoint_entrypoint}{target_name}",
                tmp_path,
            )
            # Convert XLSX columns 2-3 (0-indexed: 1, 2) → TSV
            df = pd.read_excel(tmp_path).iloc[:, 1:3].dropna()
            tsv_path = out_dir / f"rsgsheet_{run_hash}.tsv"
            df.to_csv(tsv_path, sep="\t", index=False, header=False)
            tmp_path.unlink(missing_ok=True)
            log.info("Samplesheet saved: %s", tsv_path)
            return tsv_path
        except Exception as exc:
            log.warning("SharePoint fetch failed for %s: %s", target_name, exc)
            return None

    def fetch_local(self, run_hash: str) -> Path | None:
        """Return the local raw TSV path if it exists."""
        path = self.settings.samplesheets_raw_dir / f"rsgsheet_{run_hash}.tsv"
        return path if path.exists() else None

    def index_plan(self, raw_tsv: Path, index_cycles: Sequence[int] = ()) -> IndexPlan:
        """How :meth:`fix` fits the indices to *index_cycles*, and the run's UMI kit
        (:meth:`fix` refuses samplesheets mixing UMI kits) with its samples without UMI."""
        return _index_plan(self._load_raw_tsv(raw_tsv), self._load_indices(), index_cycles)

    def fix(
        self,
        raw_tsv: Path,
        run_info,
        lanes: Sequence[int] = (),
        index_cycles: Sequence[int] = (),
    ) -> Path:
        """Convert a raw two-column TSV (sample_id, barcode_well) to an
        Illumina CSV with [Header] + [Data] sections.

        With *lanes*, a ``Lane`` column is added and every sample is listed
        once per lane (bcl2fastq then only reads those lanes).

        The UMI part of an i7 (its trailing Ns) is never written. With
        *index_cycles* (cycles of the i7 read, then of the i5 read), all indices
        get the same length (see :func:`_index_plan`): e.g. on a 17/8 run mixing
        NEXTFLEX UDI-UMI (10-nt i7 and i5) and 8-nt indices, i7s are 10 nt (8-nt
        ones padded with ``AT``) and i5s 8 nt (10-nt ones cut).

        Raises :exc:`ValueError` if validation fails (unknown users or indices,
        duplicate barcode combinations, UMI kits of different layouts in one run).
        """
        indices = self._load_indices()
        rows = self._load_raw_tsv(raw_tsv)

        errors = self.validate_rows(rows, indices, run_info.run_hash)
        if errors:
            raise ValueError(
                f"Samplesheet validation failed for run {run_info.run_hash}:\n"
                + "\n".join(f"  - {e}" for e in errors)
            )

        csv_path = (
            self.settings.samplesheets_dir
            / f"SampleSheet_{run_info.run_date}_{run_info.run_nb}_{run_info.run_hash}.csv"
        )
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        self._write_illumina_csv(
            rows, indices, run_info, csv_path, lanes=lanes, index_cycles=index_cycles
        )
        log.info("Fixed samplesheet written: %s", csv_path)
        return csv_path

    def validate_rows(
        self,
        rows: list[tuple[str, str]],
        indices: dict[str, tuple[str, str]],
        run_hash: str,
    ) -> list[str]:
        """Return a list of validation error messages (empty = valid)."""
        errors: list[str] = []

        # Check barcode wells exist in indices.txt
        for sample_id, barcode_well in rows:
            if barcode_well not in indices:
                errors.append(
                    f"Barcode well {barcode_well!r} (sample {sample_id!r}) "
                    "not found in indices.txt."
                )

        # Check all project IDs are registered in users.conf
        users_conf = self.settings.users_conf_file
        if users_conf and users_conf.exists():
            registered = self._load_registered_users(users_conf)
            for sample_id, _ in rows:
                project = _project_from_sample(sample_id)
                if project not in registered:
                    errors.append(
                        f"Project {project!r} (sample {sample_id!r}) not registered "
                        f"in {users_conf}."
                    )
        else:
            log.warning("users.conf not found at %s — skipping user validation.", users_conf)

        # Check for duplicate barcode combinations
        seen: dict[tuple[str, str], list[str]] = {}
        for sample_id, barcode_well in rows:
            if barcode_well in indices:
                i7, i5 = indices[barcode_well]
                key = (i7, i5)
                seen.setdefault(key, []).append(sample_id)
        for (i7, i5), samples in seen.items():
            if len(samples) > 1:
                errors.append(
                    f"Duplicate barcode pair ({i7}, {i5}) shared by: {', '.join(samples)}"
                )

        # One read structure per run: the UMI must sit at the same cycles for all
        umi_designs = {d: samples for d, samples in _index_designs(rows, indices).items() if d}
        if len(umi_designs) > 1:
            errors.append(
                "UMI kits with different layouts cannot be demultiplexed together: "
                + "; ".join(
                    f"{design} ({', '.join(samples)})" for design, samples in umi_designs.items()
                )
            )

        return errors

    # -------------------------------------------------------------- private

    def _fetch_raw(self, run_hash: str) -> Path | None:
        """Try SharePoint first, fall back to local file."""
        path = self.fetch_from_sharepoint(run_hash)
        if path is None:
            path = self.fetch_local(run_hash)
        return path

    def _load_indices(self) -> dict[str, tuple[str, str]]:
        """Load indices.txt → {barcode_well: (i7_sequence, i5_sequence)}."""
        indices_file = self.settings.resolved_resources_dir / "indices.txt"
        if not indices_file.exists():
            raise FileNotFoundError(f"indices.txt not found at {indices_file}")
        indices: dict[str, tuple[str, str]] = {}
        with indices_file.open() as fh:
            reader = csv.reader(fh, delimiter="\t")
            next(reader, None)  # skip header
            for row in reader:
                if len(row) >= 3:
                    indices[row[0]] = (row[1], row[2])
        return indices

    @staticmethod
    def _load_raw_tsv(path: Path) -> list[tuple[str, str]]:
        """Load raw two-column TSV → [(sample_id, barcode_well), ...]."""
        rows: list[tuple[str, str]] = []
        with path.open() as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[0] and parts[1]:
                    rows.append((parts[0].strip(), parts[1].strip()))
        return rows

    @staticmethod
    def _load_registered_users(users_conf: Path) -> set[str]:
        """Return the set of section names from users.conf ([ProjectID])."""
        parser = configparser.ConfigParser()
        parser.read(users_conf)
        return set(parser.sections())

    @staticmethod
    def _write_illumina_csv(
        rows: list[tuple[str, str]],
        indices: dict[str, tuple[str, str]],
        run_info,
        out_path: Path,
        lanes: Sequence[int] = (),
        index_cycles: Sequence[int] = (),
    ) -> None:
        # No cycle count: indices left as they are (a run without i5 read keeps its index2)
        plan = _index_plan(rows, indices, index_cycles)
        buf = StringIO()
        buf.write("[Header]\n")
        buf.write(f"Date,{run_info.run_date}\n")
        buf.write("Workflow,GenerateFASTQ\n")
        buf.write(f"Experiment Name,NSQ{run_info.run_nb}\n")
        buf.write("\n")
        buf.write("[Data]\n")
        buf.write(
            ("Lane," if lanes else "") + "Sample_ID,Sample_Name,Sample_Plate,Sample_Well,"
            "I7_Index_ID,index,I5_Index_ID,index2,Sample_Project\n"
        )
        for lane_prefix in [f"{lane}," for lane in lanes] or [""]:
            for sample_id, barcode_well in rows:
                project = _project_from_sample(sample_id)
                i7, i5 = indices.get(barcode_well, ("", ""))
                i7 = _fit(split_umi(i7)[0], plan.i7_length, _AFTER_I7)
                i5 = _fit(i5, plan.i5_length, _AFTER_I5)
                buf.write(
                    f"{lane_prefix}{sample_id},{sample_id},,{barcode_well},,{i7},,{i5},{project}\n"
                )
        out_path.write_text(buf.getvalue())


def _project_from_sample(sample_id: str) -> str:
    """Extract the project name: everything before the first digit."""
    import re

    m = re.match(r"([A-Za-z_-]+)", sample_id)
    return m.group(1) if m else sample_id

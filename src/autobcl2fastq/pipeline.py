"""Pipeline orchestration for autobcl2fastq.

``DemuxPipeline.run()`` ties together all phases:
  1. Parse the Biomics URL or local archive → :class:`RunInfo`
  2. Fetch + fix the RSG samplesheet
  3. Download (URL) or extract (local archive) the raw BCL data
  4. Add a Lane column if the run folder only holds part of the flowcell, fit the
     indices to the index cycles and, for a UMI kit, read the UMI out of the i7 read
  5. Render the Jinja2 sbatch template
  6. Submit the rendered script via :class:`~rsgutils.slurm.SbatchClient`
  7. Persist the run to the SQLite state DB
"""

from __future__ import annotations

import logging
import re
import subprocess
import tarfile
import xml.etree.ElementTree as ET
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

from jinja2 import Environment, FileSystemLoader, StrictUndefined

from . import __version__ as PACKAGE_VERSION
from .config import Settings
from .samplesheet import IndexPlan, SamplesheetManager, UmiDesign
from .state import RunRecord, StateDB

log = logging.getLogger(__name__)

_TEMPLATE_DIR = Path(__file__).parent / "templates"


# ---------------------------------------------------------------------------
# Run info
# ---------------------------------------------------------------------------


@dataclass
class RunInfo:
    """Metadata extracted from a Biomics download URL."""

    url: str
    run_name: str  # e.g. 230516_VH00537_116_AACLHW3M5
    run_date: str  # e.g. 230516
    seq_id: str  # e.g. VH00537
    run_nb: str  # e.g. 116
    run_hash: str  # e.g. AACLHW3M5

    @property
    def run_id(self) -> str:
        """Short run identifier used in file/directory names."""
        return f"{self.run_date}_{self.run_nb}_{self.run_hash}"

    @classmethod
    def from_name(cls, run_name: str, url: str) -> RunInfo:
        """Parse an Illumina run folder name (``DATE_SEQID_RUNNB_RUNHASH``).

        Anything after the 3rd underscore is the run hash, so a NovaSeq X
        single-lane folder such as ``261119_LH00922_0273_B25C2Y5LT4_3`` gives
        ``run_hash = "B25C2Y5LT4_3"``.
        """
        parts = run_name.split("_", 3)
        if len(parts) < 4 or not all(parts):
            raise ValueError(
                f"Cannot parse run name {run_name!r}. Expected format: DATE_SEQID_RUNNB_RUNHASH"
            )
        run_date, seq_id, run_nb, run_hash = parts
        return cls(
            url=url,
            run_name=run_name,
            run_date=run_date,
            seq_id=seq_id,
            run_nb=run_nb,
            run_hash=run_hash,
        )

    @classmethod
    def from_url(cls, url: str) -> RunInfo:
        """Parse a Biomics download URL into a RunInfo.

        Expected URL pattern::

            https://dl.pasteur.fr/fop/XXXX/230516_VH00537_116_AACLHW3M5__<timestamp>.tar

        Without the ``__`` separator, archive suffixes (``.tar``, ``.BCL.tar``,
        ``.tar.gz``) are stripped instead.
        """
        basename = Path(url).name
        # Strip everything from the double-underscore separator onward
        run_name = re.split(r"__", basename)[0]
        run_name = _ARCHIVE_SUFFIX.sub("", run_name)
        try:
            return cls.from_name(run_name, url=url)
        except ValueError:
            raise ValueError(
                f"Cannot parse run name from URL basename {basename!r}. "
                "Expected format: DATE_SEQID_RUNNB_RUNHASH"
            ) from None

    @classmethod
    def from_archive(cls, path: str | Path) -> RunInfo:
        """Read the run name from the top-level folder inside a local BCL archive.

        Only the first tar header is read, so this is instant even for
        multi-hundred-GB archives. The archive file name itself is ignored
        (e.g. ``PPMS29_1_251126.tar`` holding ``261119_LH00922_0273_B25C2Y5LT4_3/``).
        """
        path = Path(path).resolve()
        with tarfile.open(path, "r:*") as tf:
            member = tf.next()
            # Skip a bare "./" entry (pathlib drops leading "./" from other names)
            while member is not None and not Path(member.name).parts:
                member = tf.next()
        if member is None:
            raise ValueError(f"Archive {path} is empty.")
        top = Path(member.name).parts[0]
        try:
            return cls.from_name(top, url=str(path))
        except ValueError:
            raise ValueError(
                f"Cannot parse run name from the top-level folder {top!r} of {path}. "
                "Expected format: DATE_SEQID_RUNNB_RUNHASH"
            ) from None

    @classmethod
    def from_run_folder(cls, path: str | Path) -> RunInfo:
        """Read the run name from an already extracted run folder (e.g. ``runs/<run>/``)."""
        path = Path(path).resolve()
        if not (path / "RunInfo.xml").is_file():
            raise ValueError(f"{path} is not a run folder: it has no RunInfo.xml.")
        try:
            return cls.from_name(path.name, url=str(path))
        except ValueError:
            raise ValueError(
                f"Cannot parse run name from the folder name {path.name!r}. "
                "Expected format: DATE_SEQID_RUNNB_RUNHASH"
            ) from None

    @classmethod
    def from_source(cls, source: str) -> RunInfo:
        """Dispatch: local archive → :meth:`from_archive`, run folder →
        :meth:`from_run_folder`, otherwise :meth:`from_url`."""
        if Path(source).is_file():
            return cls.from_archive(source)
        if Path(source).is_dir():
            return cls.from_run_folder(source)
        return cls.from_url(source)


_ARCHIVE_SUFFIX = re.compile(r"(\.BCL)?\.tar(\.gz)?$", re.IGNORECASE)


def delivery_dir(reads_dir: str, sequencer: str) -> str:
    """Remote folder the FASTQs are synced to.

    ``reads_dir`` is the NextSeq folder (``.../Rsg_reads/nextseq_runs/``): NovaSeq runs
    (``nvq``) go to the ``novaseq_runs`` folder next to it.
    """
    if sequencer == "nvq":
        return f"{PurePosixPath(reads_dir).parent / 'novaseq_runs'}/"
    return reads_dir


def detect_lanes(run_dir: Path) -> tuple[list[int], int | None]:
    """Return (lanes present under ``Data/Intensities/BaseCalls/``, flowcell lane count).

    The lane count comes from ``RunInfo.xml`` (``FlowcellLayout/@LaneCount``)
    and is ``None`` when it cannot be read.
    """
    basecalls = run_dir / "Data" / "Intensities" / "BaseCalls"
    present = sorted(int(d.name[1:]) for d in basecalls.glob("L[0-9][0-9][0-9]") if d.is_dir())
    try:
        layout = ET.parse(run_dir / "RunInfo.xml").find(".//FlowcellLayout")
        lane_count = int(layout.get("LaneCount"))  # type: ignore[union-attr, arg-type]
    except (OSError, ET.ParseError, AttributeError, TypeError, ValueError):
        lane_count = None
    return present, lane_count


def read_cycles(run_dir: Path) -> list[tuple[int, bool]]:
    """Return (cycles, is an index read) for each read of the run, from ``RunInfo.xml``.

    A 50/17/8/50 run gives ``[(50, False), (17, True), (8, True), (50, False)]``;
    the list is empty when ``RunInfo.xml`` cannot be read.
    """
    try:
        run_info = ET.parse(run_dir / "RunInfo.xml")
        reads = sorted(
            (int(r.attrib["Number"]), int(r.attrib["NumCycles"]), r.get("IsIndexedRead") == "Y")
            for r in run_info.iterfind(".//Reads/Read")
        )
    except (OSError, ET.ParseError, KeyError, ValueError):
        return []
    return [(cycles, is_index) for _, cycles, is_index in reads]


@dataclass(frozen=True)
class UmiLayout:
    """Where the UMI of the run's UMI kit sits in the i7 read."""

    umi_start: int  # first UMI cycle of the i7 read (1-based)
    umi_length: int  # UMI bases read
    design: UmiDesign
    # Samples whose indices carry no UMI: the "UMI" bcl2fastq reads for them is adapter
    plain_samples: tuple[str, ...] = ()

    @property
    def umi_end(self) -> int:
        return self.umi_start + self.umi_length - 1

    @property
    def truncated(self) -> bool:
        """The i7 read stops before the end of the UMI."""
        return self.umi_length < self.design.umi_length


def umi_layout(reads: Sequence[tuple[int, bool]], plan: IndexPlan) -> UmiLayout | None:
    """The UMI that follows the i7 index of the run's UMI kit (``plan.umi``).

    Returns ``None`` without UMI kit, or when the i7 read stops before the UMI.
    """
    design = plan.umi
    index_reads = [cycles for cycles, is_index in reads if is_index]
    if design is None or not index_reads or index_reads[0] <= design.i7_length:
        return None
    return UmiLayout(
        umi_start=design.i7_length + 1,
        umi_length=min(design.umi_length, index_reads[0] - design.i7_length),
        design=design,
        plain_samples=plan.plain_samples,
    )


def bases_mask(reads: Sequence[tuple[int, bool]], plan: IndexPlan) -> str | None:
    """bcl2fastq ``--use-bases-mask`` for the run's reads and indices (``plan``).

    Index cycles past the index are ignored (``n``: ``Y50,I8n9,I8,Y50``), except
    the UMI of a UMI kit, read out of the i7 read (``Y50,I10Y7,I8,Y50``):
    bcl2fastq then writes the UMI as R2 and read 2 as R3. Indices of other kits
    in the run may cut the kit's i7 (``I8n2Y7``). ``None`` when every index read
    cycle is index: bcl2fastq's own mask.
    """
    umi = umi_layout(reads, plan)
    mask: list[str] = []
    n_index = 0
    for cycles, is_index in reads:
        if not is_index:
            mask.append(f"Y{cycles}")
            continue
        n_index += 1
        if n_index == 1 and umi:
            kit_i7 = umi.design.i7_length
            i7 = min(plan.i7_length or kit_i7, kit_i7)
            segments = [("I", i7), ("n", kit_i7 - i7), ("Y", umi.umi_length)]
        elif n_index <= 2:
            length = plan.i7_length if n_index == 1 else plan.i5_length
            segments = [("I", min(length or cycles, cycles))]
        else:
            segments = []
        segments.append(("n", cycles - sum(n for _, n in segments)))
        mask.append("".join(f"{kind}{n}" for kind, n in segments if n))
    default = [f"{'I' if is_index else 'Y'}{cycles}" for cycles, is_index in reads]
    return None if mask == default else ",".join(mask)


# ---------------------------------------------------------------------------
# Jinja2 environment
# ---------------------------------------------------------------------------


def _build_jinja_env() -> Environment:
    return Environment(
        loader=FileSystemLoader(str(_TEMPLATE_DIR)),
        undefined=StrictUndefined,
        keep_trailing_newline=True,
    )


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------


class DemuxPipeline:
    """Orchestrate BCL demultiplexing: samplesheet → BCL download → Slurm job."""

    def __init__(self, settings: Settings):
        self.settings = settings
        self._jinja = _build_jinja_env()

    # ---------------------------------------------------------------- public

    def run(
        self,
        source: str,
        *,
        samplesheet_path: Path | None = None,
        sequencer: str = "nxq",
        lanes: Sequence[int] = (),
        time_limit: str | None = None,
        split_undetermined_top: int = 0,
        reads_dir: str | None = None,
        barcode_mismatches: str | None = None,
        dry_run: bool = False,
    ) -> str:
        """Full pipeline. Returns the Slurm job ID (or ``"dry-run"``).

        The read structure comes from the run's ``RunInfo.xml``: indices get one
        length per index read (cut, or padded with adapter bases) and, when samples
        use a UMI kit (an indices.txt i7 ending in Ns, e.g. ``TAACTTGGTCNNNNNNNNN``),
        bcl2fastq reads the UMI out of the i7 read and the job appends it to the
        R1/R2 read names of those samples (see :func:`umi_layout`). Samples
        without UMI can share the run.

        Parameters
        ----------
        source:
            Biomics download URL, local path to a BCL ``.tar`` archive, or an
            already extracted run folder. For a local archive, the run name is
            read from the folder inside it and the archive is extracted in place
            (never copied nor deleted). A run folder is used as it is: when it
            is not ``runs/<run>/`` already, ``runs/<run>`` links to it.
        samplesheet_path:
            Raw RSG TSV (sample_id, barcode_well). When omitted, it is fetched
            from SharePoint or ``samplesheets_raw/``.
        sequencer:
            FASTQ rename convention: ``nxq`` for NextSeq or ``nvq`` for NovaSeq. Also picks
            the delivery folder: ``reads_dir`` for ``nxq``, the ``novaseq_runs`` folder next
            to it for ``nvq`` (see :func:`delivery_dir`).
        lanes:
            Lanes to demultiplex; adds a ``Lane`` column to the samplesheet.
            When empty, lanes are detected after extraction: if the run folder
            only holds some of the flowcell lanes (e.g. one NovaSeq X lane),
            those lanes are used.
        time_limit:
            Slurm ``--time`` for the job (e.g. ``24:00:00``). Defaults to the QOS limit.
        split_undetermined_top:
            When > 0, also split the Undetermined reads into one R1/R2 pair per
            barcode pair, for this many most abundant pairs, under a local
            ``Undetermined/`` folder (not synced to sftpcampus).
        reads_dir:
            Remote folder to sync the FASTQs to, instead of the one picked by ``sequencer``.
        barcode_mismatches:
            bcl2fastq ``--barcode-mismatches``: mismatches allowed per index,
            comma-separated per index read (e.g. ``"2,1"``). ``None`` keeps
            bcl2fastq's default (1).
        dry_run:
            Render the sbatch script and write it to disk, but do not call
            ``sbatch``.  Returns the string ``"dry-run"``.
        """
        run_info = RunInfo.from_source(source)
        log.info("Processing run %s (hash=%s)", run_info.run_name, run_info.run_hash)

        settings = self.settings
        settings.ensure_dirs()

        # ---- samplesheet ---------------------------------------------------
        # Validated and written before staging, so a bad samplesheet fails
        # before a long download/extraction.
        manager = SamplesheetManager(settings)
        if samplesheet_path is None:
            raw_samplesheet = manager.fetch_raw(run_info)
        else:
            log.info("Processing user-provided samplesheet: %s", samplesheet_path)
            raw_samplesheet = samplesheet_path
        lanes = tuple(lanes)
        samplesheet_csv = manager.fix(raw_samplesheet, run_info, lanes=lanes)

        # ---- stage BCL data --------------------------------------------
        self._stage_bcl(run_info, source)

        # ---- lanes -----------------------------------------------------
        run_dir = Path(settings.working_dir) / "runs" / run_info.run_name
        present, lane_count = detect_lanes(run_dir)
        if lanes:
            missing = sorted(set(lanes) - set(present))
            if present and missing:
                log.warning("Lane(s) %s not found in the run folder (found: %s).", missing, present)
        elif present and lane_count and len(present) < lane_count:
            # Without a Lane column, bcl2fastq looks for every flowcell lane and
            # fails with "No cbcl files found for cycle 1".
            log.warning(
                "Run folder only holds lane(s) %s of %d: adding a Lane column to the samplesheet.",
                present,
                lane_count,
            )
            lanes = tuple(present)

        # ---- index cycles and UMI (read structure from RunInfo.xml) ----
        reads = read_cycles(run_dir)
        index_cycles = [cycles for cycles, is_index in reads if is_index]
        plan = manager.index_plan(raw_samplesheet, index_cycles)
        umi = self._umi_layout(plan, reads)
        mask = bases_mask(reads, plan)
        samplesheet_csv = manager.fix(
            raw_samplesheet, run_info, lanes=lanes, index_cycles=index_cycles
        )
        log.info("Using samplesheet: %s", samplesheet_csv)

        # ---- render sbatch script --------------------------------------
        destination = reads_dir or delivery_dir(settings.reads_dir, sequencer)
        log.info("Reads will be synced to %s:%s", settings.ssh_hostname, destination)
        sbatch_path = self._render(
            run_info,
            samplesheet_csv,
            sequencer=sequencer,
            time_limit=time_limit,
            split_undetermined_top=split_undetermined_top,
            reads_dir=destination,
            barcode_mismatches=barcode_mismatches,
            bases_mask=mask,
            umi=umi,
        )

        # ---- submit to Slurm -------------------------------------------
        if dry_run:
            log.info("[dry-run] Script rendered at %s — not submitting.", sbatch_path)
            return "dry-run"

        job_id = self._submit(sbatch_path)
        log.info("Submitted Slurm job %s for run %s", job_id, run_info.run_id)

        # ---- persist to state DB ---------------------------------------
        db = StateDB(settings.db_path)
        db.insert_run(
            RunRecord(
                run_id=run_info.run_id,
                url=run_info.url,
                run_name=run_info.run_name,
                run_hash=run_info.run_hash,
                samplesheet_path=str(samplesheet_csv),
                slurm_jobid=job_id,
                sbatch_path=str(sbatch_path),
                state="submitted",
                autobcl2fastq_version=PACKAGE_VERSION,
            )
        )
        return job_id

    # --------------------------------------------------------------- private

    @staticmethod
    def _umi_layout(plan: IndexPlan, reads: Sequence[tuple[int, bool]]) -> UmiLayout | None:
        """UMI layout for the run's UMI kit (``plan.umi``) and read structure, if any."""
        design = plan.umi
        if design is None:
            return None
        if not reads:
            log.warning("Indices carry a UMI (%s) but RunInfo.xml has no reads.", design)
            return None
        i7_cycles = next((cycles for cycles, is_index in reads if is_index), 0)
        layout = umi_layout(reads, plan)
        if layout is None:
            log.warning(
                "Indices carry a UMI (%s) but the i7 read stops after %d cycles: no UMI to read.",
                design,
                i7_cycles,
            )
        elif layout.truncated:
            log.warning(
                "The i7 read has %d cycles: %d-nt index + only %d of the %d UMI bases. "
                "Sequence %d i7 cycles to read the whole UMI.",
                i7_cycles,
                design.i7_length,
                layout.umi_length,
                design.umi_length,
                design.i7_length + design.umi_length,
            )
        else:
            log.info("UMI: cycles %d-%d of the i7 read.", layout.umi_start, layout.umi_end)
        if layout and layout.plain_samples:
            log.info("Samples without UMI: %s", ", ".join(layout.plain_samples))
        return layout

    def _stage_bcl(self, run_info: RunInfo, source: str) -> None:
        """Unpack the BCL data into ``runs/``.

        A URL is downloaded into ``runs/`` and the tar deleted once extracted.
        A local archive is extracted in place: never copied, never deleted.
        An extracted run folder is used as it is; one outside ``runs/`` is
        linked from ``runs/<run>``, never copied.
        """
        runs_dir = Path(self.settings.working_dir) / "runs"
        runs_dir.mkdir(parents=True, exist_ok=True)

        source_path = Path(source)
        if source_path.is_dir():
            self._link_run_folder(source_path, runs_dir / run_info.run_name)
            return
        downloaded = not source_path.is_file()

        if downloaded:
            tar_file = runs_dir / source_path.name
            log.info("Downloading BCL data to %s", tar_file)
            curl_cmd = ["curl", "-L"]
            if tar_file.exists():
                # Only fetch newer data (resume-like behaviour)
                curl_cmd += ["-z", str(tar_file)]
            curl_cmd += [source, "-o", str(tar_file)]
            subprocess.run(curl_cmd, check=True)
        else:
            tar_file = source_path

        log.info("Unpacking %s into %s", tar_file, runs_dir / run_info.run_name)
        subprocess.run(
            ["tar", "-xf", str(tar_file), "--directory", str(runs_dir)],
            check=True,
        )
        if downloaded:
            tar_file.unlink(missing_ok=True)

    @staticmethod
    def _link_run_folder(run_dir: Path, target: Path) -> None:
        """Make ``target`` (``runs/<run>``) the extracted ``run_dir``, without copying it.

        Raises :exc:`FileExistsError` if ``target`` already holds another folder.
        """
        if target.exists() and target.resolve() == run_dir.resolve():
            log.info("Run folder already in place: %s", target)
            return
        if target.exists() or target.is_symlink():
            raise FileExistsError(
                f"{target} already exists and is not {run_dir.resolve()}: "
                "move it away, or pass it as the run folder."
            )
        target.symlink_to(run_dir.resolve(), target_is_directory=True)
        log.info("Linked run folder %s -> %s", target, run_dir.resolve())

    def _render(
        self,
        run_info: RunInfo,
        samplesheet_path: Path,
        *,
        sequencer: str = "nxq",
        time_limit: str | None = None,
        split_undetermined_top: int = 0,
        reads_dir: str | None = None,
        barcode_mismatches: str | None = None,
        bases_mask: str | None = None,
        umi: UmiLayout | None = None,
    ) -> Path:
        """Render the sbatch Jinja2 template; write and return the script path."""
        settings = self.settings
        ctx = {
            "run": run_info,
            "hpc": settings.hpc,
            "ssh_hostname": settings.ssh_hostname,
            "working_dir": settings.working_dir,
            "destination": reads_dir or delivery_dir(settings.reads_dir, sequencer),
            "email": settings.mail.address,
            "samplesheet_path": str(samplesheet_path),
            "resources_dir": str(settings.resolved_resources_dir),
            "log_dir": str(settings.log_dir),
            "autobcl2fastq_version": PACKAGE_VERSION,
            "sequencer": sequencer,
            "time_limit": time_limit,
            "split_undetermined_top": split_undetermined_top,
            "barcode_mismatches": barcode_mismatches,
            "bases_mask": bases_mask,
            "umi": umi,
            "submitted_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
        rendered = self._jinja.get_template("process_run.sh.j2").render(**ctx)

        settings.sbatch_archive_dir.mkdir(parents=True, exist_ok=True)
        sbatch_path = settings.sbatch_archive_dir / f"{run_info.run_id}.sh"
        sbatch_path.write_text(rendered)
        sbatch_path.chmod(0o755)
        log.debug("Rendered sbatch script: %s", sbatch_path)
        return sbatch_path

    def _submit(self, sbatch_path: Path) -> str:
        """Call sbatch and return the Slurm job ID."""
        from rsgutils.slurm import SbatchClient

        client = SbatchClient(self.settings.slurm.sbatch_bin)
        return client.submit(sbatch_path)

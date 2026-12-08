"""rich-click CLI for autobcl2fastq."""

from __future__ import annotations

import logging
import re
import sys
import tarfile
from pathlib import Path

import rich_click as click
from rich.console import Console
from rich.table import Table

from . import __version__
from .config import Settings

console = Console()
log = logging.getLogger("autobcl2fastq")

click.rich_click.USE_RICH_MARKUP = True
click.rich_click.STYLE_HELPTEXT = ""


# ---------------------------------------------------------------------------
# Root group
# ---------------------------------------------------------------------------


@click.group()
@click.version_option(version=__version__, prog_name="autobcl2fastq")
@click.option("--config", type=click.Path(path_type=Path), default=None, hidden=True)
@click.pass_context
def cli(ctx: click.Context, config: Path | None) -> None:
    """Automated BCL demultiplexing pipeline for Illumina NextSeq runs.

    Uses shared RSG infrastructure (IMAP, SMTP, Slurm) from ``rsgutils``.
    Run [bold]rsgutils setup[/bold] once per machine to store the shared
    IMAP/SMTP password.
    """
    ctx.ensure_object(dict)
    ctx.obj["settings"] = Settings.load(config)
    logging.basicConfig(
        level=ctx.obj["settings"].log_level,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )


# ---------------------------------------------------------------------------
# Run commands
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Daemon commands
# ---------------------------------------------------------------------------


@cli.group("daemon")
def daemon_group() -> None:
    """Manage the autobcl2fastq background daemon."""


@daemon_group.command("start")
@click.pass_context
def daemon_start(ctx: click.Context) -> None:
    """Start the daemon in the foreground (used by the systemd service)."""
    from .daemon import Daemon

    settings: Settings = ctx.obj["settings"]
    Daemon(settings).run_forever()


@daemon_group.command("run")
@click.pass_context
def daemon_run(ctx: click.Context) -> None:  # alias for start
    """Alias for [bold]daemon start[/bold]."""
    from .daemon import Daemon

    settings: Settings = ctx.obj["settings"]
    Daemon(settings).run_forever()


@daemon_group.command("stop")
def daemon_stop() -> None:
    """Stop the systemd user service."""
    import subprocess

    console.print("[yellow]Stopping autobcl2fastq.service...[/yellow]")
    subprocess.run(["systemctl", "--user", "stop", "autobcl2fastq.service"], check=False)


@daemon_group.command("restart")
def daemon_restart() -> None:
    """Restart the systemd user service."""
    import subprocess

    console.print("[yellow]Restarting autobcl2fastq.service...[/yellow]")
    subprocess.run(["systemctl", "--user", "restart", "autobcl2fastq.service"], check=False)


@daemon_group.command("status")
def daemon_status() -> None:
    """Show the status of the systemd user service."""
    import subprocess

    subprocess.run(["systemctl", "--user", "status", "autobcl2fastq.service"], check=False)


# ---------------------------------------------------------------------------
# Run commands
# ---------------------------------------------------------------------------


def _validate_url(
    ctx: click.Context,  # noqa: ARG001
    param: click.Parameter,  # noqa: ARG001
    value: str | None,
) -> str | None:
    """Validate --url: accept remote URLs, existing local tar files or run folders."""
    if value is None:
        return None
    if value.startswith(("http://", "https://", "ftp://")):
        return value
    path = Path(value)
    if not path.exists():
        raise click.BadParameter(f"URL, archive or run folder does not exist: {value}")
    if not (path.is_file() or path.is_dir()):
        raise click.BadParameter(f"Not an archive file nor a run folder: {value}")
    return value


_BARCODE_MISMATCHES = re.compile(r"[012](,[012])*")


def _validate_barcode_mismatches(
    ctx: click.Context,  # noqa: ARG001
    param: click.Parameter,  # noqa: ARG001
    value: str | None,
) -> str | None:
    """Validate --barcode-mismatches as bcl2fastq takes it: 0, 1 or 2 per index read."""
    if value is None or _BARCODE_MISMATCHES.fullmatch(value):
        return value
    raise click.BadParameter(
        f"{value!r}: give 0, 1 or 2 mismatches, comma-separated per index read (e.g. 2,1)."
    )


_SLURM_TIME = re.compile(r"(\d+-)?\d+(:\d{1,2}){0,2}")


def _validate_time(
    ctx: click.Context,  # noqa: ARG001
    param: click.Parameter,  # noqa: ARG001
    value: str | None,
) -> str | None:
    """Validate --time against the Slurm formats ([D-]HH:MM:SS, MM, D-HH, ...)."""
    if value is None or _SLURM_TIME.fullmatch(value):
        return value
    raise click.BadParameter(f"{value!r} is not a Slurm time (e.g. 24:00:00, 1-00:00:00, 90).")


@cli.command("run")
@click.option(
    "--url",
    required=True,
    callback=_validate_url,
    help="Biomics download URL, local path to a BCL .tar archive "
    "(run name read from the folder inside the archive, whatever its file name), "
    "or an extracted run folder (used in place; linked from runs/ if elsewhere).",
)
@click.option(
    "--samplesheet",
    type=click.Path(exists=True, path_type=Path),
    default=None,
    help="Raw RSG TSV samplesheet (two columns: sample_id, barcode_well). Will be processed to Illumina CSV.",
)
@click.option(
    "--sequencer",
    type=click.Choice(["nxq", "nvq"], case_sensitive=False),
    default="nxq",
    show_default=True,
    help="Sequencer type controlling FASTQ rename convention and delivery folder "
    "(nvq: the novaseq_runs folder next to reads_dir).",
)
@click.option(
    "--reads-dir",
    default=None,
    help="Remote folder the FASTQs are synced to (default: reads_dir for nxq, "
    "its novaseq_runs sibling for nvq).",
)
@click.option(
    "--lane",
    "lanes",
    type=click.IntRange(min=1),
    multiple=True,
    help="Lane(s) to demultiplex (repeatable); adds a Lane column to the samplesheet. "
    "By default, detected after extraction when the run folder only holds part of the "
    "flowcell (e.g. a single NovaSeq X lane).",
)
@click.option("--partition", default=None, help="Slurm partition (default: hpc.partition).")
@click.option(
    "--qos",
    default=None,
    help="Slurm QOS (default: hpc.qos). 'fast' is capped at 2 h: use 'normal' for "
    "NovaSeq runs (and --partition common, as 'dedicated' refuses it).",
)
@click.option(
    "--time",
    "time_limit",
    default=None,
    callback=_validate_time,
    help="Slurm time limit, e.g. 24:00:00 (default: the QOS limit).",
)
@click.option(
    "--cpus",
    type=click.IntRange(min=3),
    default=None,
    help="Slurm --cpus-per-task; FastQC/fastq_screen use cpus - 2 threads (default: hpc.cpus_per_task).",
)
@click.option("--mem", default=None, help="Slurm --mem, e.g. 128G (default: hpc.mem).")
@click.option(
    "--split-undetermined",
    is_flag=True,
    help="Also split Undetermined reads by barcode pair into a local Undetermined/ folder (not synced).",
)
@click.option(
    "--split-undetermined-top",
    type=click.IntRange(min=1),
    default=20,
    show_default=True,
    help="Number of most abundant undetermined barcode pairs to split out.",
)
@click.option(
    "--barcode-mismatches",
    default=None,
    callback=_validate_barcode_mismatches,
    help="Mismatches bcl2fastq allows per index, comma-separated per index read "
    "(e.g. 2,1 when the i7 read has two cycles of N calls). Default: bcl2fastq's, 1.",
)
@click.option("--dry-run", is_flag=True, help="Render the sbatch script but do not submit.")
@click.pass_context
def run_cmd(
    ctx: click.Context,
    url: str,
    samplesheet: Path | None,
    sequencer: str,
    reads_dir: str | None,
    lanes: tuple[int, ...],
    partition: str | None,
    qos: str | None,
    time_limit: str | None,
    cpus: int | None,
    mem: str | None,
    split_undetermined: bool,
    split_undetermined_top: int,
    barcode_mismatches: str | None,
    dry_run: bool,
) -> None:
    """Manually trigger demultiplexing of a single run (Biomics URL, local archive or run folder).

    \b
    Example, one NovaSeq X lane from a local archive:
      autobcl2fastq run --url PPMS29_1_251126.tar \\
          --samplesheet PPMS29_1_251126.samplesheet.csv --sequencer nvq \\
          --partition common --qos normal --time 24:00:00

    \b
    Example, a run already extracted in runs/ (e.g. after its URL expired):
      autobcl2fastq run --url runs/261104_VH01685_563_AAJKH22M5 \\
          --samplesheet rsgsheet_AAJKH22M5.tsv
    """
    from .notifier import Notifier
    from .pipeline import DemuxPipeline, RunInfo

    settings: Settings = ctx.obj["settings"]
    hpc_overrides = {
        key: value
        for key, value in {
            "partition": partition,
            "qos": qos,
            "cpus_per_task": cpus,
            "threads": cpus - 2 if cpus else None,
            "mem": mem,
        }.items()
        if value is not None
    }
    if hpc_overrides:
        settings = settings.model_copy(
            update={"hpc": settings.hpc.model_copy(update=hpc_overrides)}
        )
    pipeline = DemuxPipeline(settings)

    source = url
    try:
        run_info = RunInfo.from_source(source)
    except (OSError, ValueError, tarfile.TarError) as exc:
        console.print(f"[red]Error: {exc}[/red]")
        sys.exit(1)
    notifier = Notifier(settings)

    try:
        job_id = pipeline.run(
            source,
            samplesheet_path=samplesheet,
            sequencer=sequencer,
            lanes=lanes,
            time_limit=time_limit,
            split_undetermined_top=split_undetermined_top if split_undetermined else 0,
            reads_dir=reads_dir,
            barcode_mismatches=barcode_mismatches,
            dry_run=dry_run,
        )
    except Exception as exc:
        notifier.notify_error(str(exc), run_name=run_info.run_name)
        console.print(f"[red]Error: {exc}[/red]")
        sys.exit(1)

    if dry_run:
        console.print("[yellow]Dry run: sbatch script written but not submitted.[/yellow]")
    else:
        console.print(f"[green]Run {run_info.run_id} submitted (Slurm job {job_id}).[/green]")
        # Send start notification
        from .samplesheet import SamplesheetManager

        ss_path = samplesheet or SamplesheetManager(settings).fetch_local(run_info.run_hash)
        if ss_path:
            notifier.notify_start(run_info, ss_path)


@cli.command("poll-once")
@click.option("--verbose", is_flag=True, help="Show detailed progress information.")
@click.pass_context
def poll_once(ctx: click.Context, verbose: bool) -> None:
    """Single daemon iteration: check inbox + poll sacct for active runs.

    Safe to call from a cron job or systemd timer.
    """
    from .daemon import Daemon

    settings: Settings = ctx.obj["settings"]
    if verbose:
        console.print("[cyan]Starting poll iteration...[/cyan]")
    Daemon(settings).run_once()
    if verbose:
        console.print("[cyan]Poll complete.[/cyan]")


# ---------------------------------------------------------------------------
# Status command
# ---------------------------------------------------------------------------


@cli.command("status")
@click.option("--limit", default=20, show_default=True, help="Number of runs to show.")
@click.option(
    "--state",
    type=click.Choice(["submitted", "running", "completed", "failed", "notified"]),
    default=None,
)
@click.pass_context
def status_cmd(ctx: click.Context, limit: int, state: str | None) -> None:
    """Display recent run states."""
    from .state import StateDB

    settings: Settings = ctx.obj["settings"]
    db = StateDB(settings.db_path)
    runs = db.list_runs(state=state, limit=limit)

    if not runs:
        console.print("[yellow]No runs found.[/yellow]")
        return

    table = Table(title="autobcl2fastq runs", show_lines=False)
    table.add_column("run_id", style="cyan")
    table.add_column("slurm_jobid")
    table.add_column("state")
    table.add_column("sacct_state")
    table.add_column("submitted_at")

    for r in runs:
        state_style = (
            "green" if r.state == "completed" else "red" if r.state == "failed" else "yellow"
        )
        table.add_row(
            r.run_id,
            r.slurm_jobid or "—",
            f"[{state_style}]{r.state}[/{state_style}]",
            r.sacct_state or "—",
            (r.submitted_at or "—")[:19],
        )

    console.print(table)

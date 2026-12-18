## Usage

To demultiplex a run for which a link to the data archive has been sent by
Biomics:

```sh
/pasteur/helix/projects/rsg_fast/jaseriza/autobcl2fastq/bin/autobcl2fastq_biomics.sh \
    --url <BIOMICS_URL>
```

With a CRON job, to automatically check for new Biomics runs and
demultiplex them:

```sh
/pasteur/helix/projects/rsg_fast/jaseriza/autobcl2fastq/bin/autobcl2fastq_biomics.sh
```

## Options

```sh
--email <EMAIL>                  | Default: jaseriza@pasteur.fr"
                                     Email address for notifications."
--ssh_hostname <SSH_HOSTNAME>    | Default: sftpcampus"
                                     Alias for access to sftpcampus set up in your ~/.ssh/config."
--reads_dir <DESTINATION>        | Default: /pasteur/gaia/projets/p02/Rsg_reads/nextseq_runs/"
                                     Directory where the reads are going to be copied (available from sftpcampus)."
--working_dir <WORKING_DIR>      | Default: /pasteur/appa/scratch/jaseriza/autobcl2fastq/"
                                     Directory where demultiplexing takes place (available from maestro)."
                                     Samplesheets are going to be formatted and backed up here."
--sbatch_dir <SBATCH_DIR>        | Default: /opt/hpc/slurm/current/bin/"
                                     Directory for sbatch dependency."
```

## Dependencies

### SSH config

SSH key-based, passwordless access must be set up in `~/.ssh/config` to acces
the server where demultiplexed reads will be copied.

### Secrets

Several secrets have to be defined for automated fetching from Biomics:

- `password`: Pasteur email password

### Python environment for email checking

A `micromamba` environment named `autobcl2fastq` must be created with
the dependencies listed in `environment.yml`.

```shell
micromamba env create -f environment.yml
```

## UMI runs (e.g. NEXTFLEX UDI-UMI)

Runs whose libraries carry a UMI after the i7 index (e.g. a `50/17/8/50` or
`50/19/10/50` run with NEXTFLEX UDI-UMI adapters) are detected and handled
automatically:

- In `indices.txt`, a UMI kit's i7 is written as in the vendor's table: index,
  then one `N` per UMI base (`UDIUMI0001  TAACTTGGTCNNNNNNNNN  GTCGTGAATC`).
  Use these IDs (`UDIUMI0001`–`UDIUMI0096`) as `barcode_well` in the RSG sheet.
- The cycles of each read come from the run's `RunInfo.xml`. The index read
  cycles after the i7 index are the UMI. bcl2fastq gets the matching
  `--use-bases-mask` (e.g. `Y50,I10Y7,I8,Y50`; `Y50,I8n9,I8,Y50` for a 17/8
  run without UMI libraries), and indices longer than their read are cut to
  its length (a 10-nt i5 read in 8 cycles).
- Every UMI sample gets `*_R1.fq.gz` and `*_R2.fq.gz` with the UMI appended to the
  read names, as `umi_tools extract` would write it:
  `@<read>_<UMI> <comment>`. Use `umi_tools dedup --paired` directly on
  the aligned BAM.
- `*_UMI.fq.gz` (the UMI reads) stay local with the index reads `*_I{1,2}.fq.gz`.
- UMI and non-UMI libraries can share a run. bcl2fastq reads the same cycles
  for every sample, so the indices get one length per index read: shorter ones
  are padded with the adapter bases the sequencer reads after them (`AT` from
  P7 after an i7; `GT` from P5 after an i5 on NextSeq 1000/2000 and NovaSeq X),
  longer ones cut. On a 17/8 run, an 8-nt i7 becomes `ATTACTCG` + `AT`. Samples without UMI get no `*_UMI.fq.gz` (that read only
  holds adapter bases for them) and keep their read names. Only UMI kits with
  different layouts cannot share a run.

With a 10-nt i7, a 17-cycle i7 read only covers 7 of the 9 UMI bases: the job
still runs, and the logs and completion email say so. 19 i7 cycles read the
whole UMI.

# PTM

Re-analysis of public PRIDE proteomics datasets (human brain tissue and
AD patient fibroblasts) for modifications on NAD/nucleotide
phosphoribosyltransferases and NAD-synthesis enzymes.

Modifications of interest: deamidation, methylation, acetylation,
phosphoribosylation (+212.0086 Da) and ADP-ribosylation (+541.0611 Da).
Search engine: MSFragger/FragPipe (licence key supplied by the user, never
committed).

## Status

| Step | What | State |
|-|-|-|
| 0 | `bin/fetch_manifest.py`, `bin/plan_batches.py`: list PRIDE files, plan download batches under the BeeGFS budget | run by the user; 9 datasets, 1.195 TB raw |
| 1 | intake: download (pridepy), MD5 check, acquisition metadata (Nextflow) | written and stub-tested; PXD059089 pilot pending |
| 2+ | search, FDR, target filtering, report | not started |

## Layout

```
assets/          accession list and other small inputs
bin/             standalone scripts (also on PATH for Nextflow processes)
conf/            per-site params files (cluster paths live here, not in code)
modules/local/   Nextflow processes
docs/            notes and decisions
tests/           pytest tests on synthetic data
nextflow.config  parameters and the `slurm` profile
pixi.toml        software environments (pixi.lock pins every package)
.singularity/recipes/  Singularity recipes (images built with scripts/build_containers.sh)
scripts/         one-off setup scripts (container builds)
```

## Storage

- Launch Nextflow from the project directory on BeeGFS; `work/` and
  `.singularity/` live there. Never launch from NFS (`/home/bradlem9/isilon/`):
  it has no file locking.
- Raw files and intermediates are processed one batch at a time and deleted
  after the batch's results are published, to stay under the 5 TB BeeGFS cap.
- Final tables and reports are copied (not linked) to the NFS publish directory.

## Software environment (pixi)

Python and Bioconda tools are provisioned with [pixi](https://pixi.prefix.dev)
from `pixi.toml` and the committed `pixi.lock` (linux-64 and osx-arm64).

- `default` environment: Python 3.13.18 and pridepy 0.0.16, used by the
  scripts in `bin/` and baked into `.singularity/recipes/ptm-python.def`.
- `test` environment: `default` plus pytest 9.1.1.

```bash
pixi install --locked      # once, from the repository directory
pixi run test              # unit tests
pixi task list             # fetch-manifest, plan-batches, make-samplesheet, test
```

## Containers

Every process runs in a pinned Singularity container.

| Process | Container |
|-|-|
| DOWNLOAD_FILE | `quay.io/biocontainers/pridepy:0.0.16--pyhdfd78af_0` |
| RAW_METADATA | `quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1` |
| SUMMARISE_RAWMETA | `quay.io/biocontainers/pyteomics:4.7.5--pyh7e72e81_0` |

`.singularity/recipes/ptm-python.def` builds an image of the pixi `default`
environment (Python 3.13.18, pridepy 0.0.16) from `pixi.lock`, for the
processes that run Python. Images are built with Wave and published as public
ORAS artifacts on Docker Hub by `scripts/build_containers.sh`; once published,
DOWNLOAD_FILE and SUMMARISE_RAWMETA will reference the `oras://` URI in place
of the biocontainers above. See [docs/containers.md](docs/containers.md) for
how to build, when to rebuild, and the record of published images.

```bash
bash scripts/build_containers.sh --check        # which images need a rebuild
bash scripts/build_containers.sh ptm-python     # build selected recipes
```

The recipe needs no local files: it downloads `pixi.toml` and `pixi.lock` from
this repository on GitHub at a pinned commit and checks their SHA-256
checksums. When `pixi.toml` or `pixi.lock` change, update the commit and both
checksums in the recipe's `%post` section, then rebuild.

## Step 0: manifest and batch plan

```bash
pixi run fetch-manifest --accessions assets/accessions.txt --outdir step0
pixi run plan-batches --summary step0/dataset_summary.tsv \
    --manifest step0/manifest.tsv --available-tb <free TB> --outdir step0/plan
```

Downloads metadata only, no raw data.

## Step 1 (cluster): intake

Downloads the RAW and SDRF files of one batch with pridepy over FTP (HTTPS to
the PRIDE file server is refused from the cluster), checks each file's size and
MD5 against the step 0 manifest, reads
acquisition metadata from every RAW file (ThermoRawFileParser 1.4.5), and
publishes per-file and per-dataset acquisition tables to NFS.

```bash
# make the samplesheet for a batch
pixi run make-samplesheet --manifest step0/manifest.tsv \
    --summary step0/dataset_summary.tsv --accessions PXD059089 --out pilot.csv
# cluster, from the BeeGFS project directory
mkdir -p logs          # once: Slurm does not create the --output directory
sbatch run_slurm.sh pilot.csv pilot
```

Logs: the head job's stdout and stderr go to `logs/ptm_nf_<job id>.log` and
the Nextflow log to `logs/nextflow_<batch>.log`, both on BeeGFS. Per-task logs
stay in each task's work directory (`.command.log`, `.command.err`).

Outputs on NFS under `<publish_dir>/step1/<batch>/`: `rawfile_acquisition.tsv`,
`dataset_acquisition.tsv`, `<accession>/sdrf/`, `pipeline_info/`.
RAW files stay in `work_<batch>/` on BeeGFS until the batch is finished.

Stub test (no containers, no Slurm):

```bash
nextflow run main.nf -profile test -stub-run \
    --samplesheet tests/data/stub_samplesheet.csv --publish_dir /tmp/ptm_stub --batch stub
```

## Running on another Slurm cluster

The Slurm settings in this repository are written for the authors' cluster.
Before running elsewhere, check and adapt them to your site:

- **Wall time:** no job or process sets a time limit, because the authors'
  cluster has none by default. If your cluster requires one, add `-t/--time`
  to `run_slurm.sh` and a `time` setting to the processes in `nextflow.config`
  (or a profile of your own) that fits your queue limits.
- **Partition:** `defq` is used in `run_slurm.sh` (`#SBATCH --partition`) and
  in the `slurm` profile (`process.queue`). Change both to a partition you can
  use.
- **CPU and memory requests:** set per process in `nextflow.config`
  (`withName:` blocks) and for the head job in `run_slurm.sh`. Check them
  against your nodes and any per-job limits.
- **Mail user:** `run_slurm.sh` sends job-end mail to the authors
  (`#SBATCH --mail-user`). Replace it with your address or remove the
  `--mail-user` and `--mail-type` lines.
- **Modules and containers:** `module load nextflow singularity` assumes
  environment modules named this way; adjust to how your site provides
  Nextflow 25.10.2 and Singularity.

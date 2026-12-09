# PTM

Re-analysis of public PRIDE proteomics datasets (human brain tissue and
AD patient fibroblasts) for modifications on NAD/nucleotide
phosphoribosyltransferases and NAD-synthesis enzymes.

Modifications searched: deamidation, methylation (mono-, di-, tri-),
acetylation, phosphorylation, phosphoribosylation (+212.0086 Da) and
ubiquitination (GlyGly remnant); see `conf/search_mods.tsv`.
Search engine: MSFragger/FragPipe (licence keys supplied by each user as
Nextflow secrets, never committed).

## Status

| Step | What | State |
|-|-|-|
| 0 | `bin/fetch_manifest.py`, `bin/plan_batches.py`: list PRIDE files, plan download batches under the BeeGFS budget | run by the user; 9 datasets, 1.195 TB raw |
| 1 | intake: download (pridepy), MD5 check, acquisition metadata (Nextflow) | PXD059089 pilot run by the user |
| 2 | search database, FragPipe searches (1% FDR), target-gene site report | written and stub-tested; pilot not yet run |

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
.singularity/recipes/  Singularity recipes of the published images (for reference)
scripts/         maintainer scripts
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

Every process runs in a pinned Singularity container, pulled automatically
when the pipeline runs; nothing needs to be built.

| Process | Container |
|-|-|
| DOWNLOAD_ACCESSION | `ptm-python` (`oras://docker.io/bradlem9/ptm-python:1c1d12cb2db674f7`) |
| RAW_METADATA | `quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1` |
| SUMMARISE_RAWMETA | `ptm-python` (`oras://docker.io/bradlem9/ptm-python:1c1d12cb2db674f7`) |
| MAKE_FASTA, FRAGPIPE_SEARCH | `quay.io/biocontainers/fragpipe:24.0--hdfd78af_2` (FragPipe 24.0, MSFragger 4.4.1, Philosopher 5.1.3) |
| TARGET_REPORT | `ptm-python` (`oras://docker.io/bradlem9/ptm-python:1c1d12cb2db674f7`) |

`ptm-python` (Python 3.13.18 and pridepy 0.0.16) is made for this pipeline and
published as a public ORAS artifact on Docker Hub. Processes look up its
address by name in `docs/containers.tsv` when the run starts, and the run stops
before any task if a needed image is not listed there. See
[docs/containers.md](docs/containers.md).

## Step 0: manifest and batch plan

```bash
pixi run fetch-manifest --accessions assets/accessions.txt --outdir step0
pixi run plan-batches --summary step0/dataset_summary.tsv \
    --manifest step0/manifest.tsv --available-tb <free TB> --outdir step0/plan
```

Downloads metadata only, no raw data.

## Step 1 (cluster): intake

Downloads the RAW and SDRF files of one batch with pridepy over Aspera (the
`ascp` client bundled with pridepy; TCP/UDP port 33001 must be open from the
compute nodes), checks each file's size and MD5 against the step 0 manifest,
reads acquisition metadata from every RAW file (ThermoRawFileParser 1.4.5), and
publishes per-file and per-dataset acquisition tables to NFS.

Each accession is downloaded by one task with a single
`pridepy download-files-by-list` call, so PRIDE's web API is asked for the
file list once per accession rather than once per file. PRIDE rejects bursts
of requests, so downloads are also paced:

| Parameter | Default | Meaning |
|-|-|-|
| `max_downloads` | 1 | accessions downloaded at once |
| `download_protocol` | `aspera` | pridepy `-p` (`aspera`, `ftp`, `s3`, `globus`) |
| `aspera_max_bandwidth` | `100M` | Aspera rate cap per download |
| `download_stagger` | 1 | seconds between the first API requests of accessions downloaded at once |
| `download_retry_waits` | `[60, 120, 240, 480]` | seconds before each retry of a failed pridepy call (files already downloaded are kept) |

The `slurm` profile also submits at most one job per second. A file whose size
or MD5 does not match the manifest fails at once (no retry).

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

## Step 2 (cluster): search and target report

Runs in the same pipeline as step 1, after the acquisition tables; with
`-resume`, a batch whose step 1 has finished goes straight to the searches.

1. **Search database** (`MAKE_FASTA`, once per project): the UniProt human
   reference proteome (`proteome_id`, UP000005640), Swiss-Prot reviewed
   canonical sequences only, plus common contaminants and reversed decoys,
   built with `philosopher database`. Stored in
   `<project_dir>/resources/fasta/` and reused by every later run and batch,
   so all datasets are searched against the same release. The UniProt release,
   download time and entry counts are in `*_fasta_info.tsv` (also on NFS under
   `<publish_dir>/resources/fasta/`). The task fails if the entry count differs
   from UniProt's or a target gene symbol is missing.
2. **Searches** (`FRAGPIPE_SEARCH`, FragPipe 24.0 headless): every dataset is
   searched twice, once per entry of `searches`, with all its RAW files in one
   search and 1% FDR at PSM, peptide and protein level (Percolator,
   ProteinProphet, Philosopher), and PTMProphet localisation. The FragPipe
   workflow is generated inside the task from FragPipe's own template
   (`bin/make_fragpipe_workflow.py`):
   - modifications from `conf/search_mods.tsv`;
   - label, alkylation, enzyme and template per dataset from
     `assets/search_settings.tsv` (a dataset without a row stops the run);
   - fragment tolerance from the MS2 analyser measured in step 1
     (ion trap 0.6 Da, Orbitrap 20 ppm).
   No quantification is run.
3. **Target report** (`TARGET_REPORT`): modification sites on the genes in
   `assets/target_genes.tsv`, with PSM counts, best scores, localisation and
   caveat flags. Nothing is filtered on score or localisation.

| Parameter | Default | Meaning |
|-|-|-|
| `proteome_id` | `UP000005640` | UniProt proteome for the search database |
| `searches` | `['common', 'phospho']` | searches per dataset (names in `conf/search_mods.tsv`) |
| `search_missed_cleavages` | 3 | trypsin missed cleavages (a modified K is not cleaved) |
| `search_max_mods` | 5 | variable modifications per peptide, TMT tags included |
| `search_max_combinations` | 5000 | MSFragger modified forms per peptide |
| `search_db_slices` | 1 | MSFragger database slices; raise if a search runs out of memory |
| `report_flag_loc_prob` | 0.75 | sites localised below this are flagged, not removed |

**Licence keys.** The FragPipe container needs an MSFragger and an IonQuant
key (free for academic use, from
<http://msfragger-upgrader.nesvilab.org/upgrader/> and
<https://msfragger.arsci.com/ionquant/>). Store them once per user as Nextflow
secrets; they are never written to the repository, params or logs:

```bash
# cluster, login node
module load nextflow
read -rs -p "MSFragger key: " K; echo; nextflow secrets set MSFRAGGER_KEY "$K"; unset K
read -rs -p "IonQuant key: "  K; echo; nextflow secrets set IONQUANT_KEY  "$K"; unset K
nextflow secrets list
```

Outputs on NFS under `<publish_dir>/step2/<batch>/<accession>/`:

- `<search>/`: `psm.tsv`, `peptide.tsv`, `protein.tsv` (FDR-filtered),
  `fragpipe.workflow` (the exact settings used), `search_params.tsv`, FragPipe
  log.
- `target_report/`: `target_sites.tsv`, `target_gene_summary.tsv`,
  `target_report_counts.tsv`.

## Stub test (no containers, no Slurm)

Stub runs need the two secrets to exist; any value works.

```bash
nextflow run main.nf -profile test -stub-run \
    --samplesheet tests/data/stub_samplesheet.csv --batch stub \
    --publish_dir /tmp/ptm_stub --project_dir /tmp/ptm_stub_project \
    --containers_tsv tests/data/containers.tsv \
    --search_settings tests/data/stub_search_settings.tsv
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
- **FragPipe licence keys:** each user needs their own MSFragger and IonQuant
  keys stored as Nextflow secrets (see step 2). Keys are licensed to a person
  and must not be shared.
- **Modules and containers:** `module load nextflow singularity` assumes
  environment modules named this way; adjust to how your site provides
  Nextflow 25.10.2 and Singularity.

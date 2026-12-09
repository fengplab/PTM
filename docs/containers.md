# Containers

Every pipeline process runs in a Singularity image pinned to an exact tag.
Images are pulled automatically on first use and kept in the project's
Singularity cache (`.singularity/images/` in the launch directory), so each
image is downloaded once per project directory. Running the pipeline needs no
account with any container service.

## Images used by the pipeline

| Process | Image |
|-|-|
| DOWNLOAD_ACCESSION | `ptm-python` |
| RAW_METADATA | `quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1` |
| SUMMARISE_RAWMETA | `ptm-python` |
| MAKE_FASTA, FRAGPIPE_SEARCH | `quay.io/biocontainers/fragpipe:24.0--hdfd78af_2` |
| TARGET_REPORT | `ptm-python` |

## Images published for this pipeline

Images made for this pipeline are public ORAS artifacts on Docker Hub, one
repository per image, pulled as `oras://docker.io/bradlem9/<name>:<tag>`.
Pulling them needs a Singularity version that supports `oras://` URIs.

[`containers.tsv`](containers.tsv) is the authoritative list. The pipeline
reads it when a run starts (`params.containers_tsv`) and gives each process the
image recorded under its name; a run stops before any task if a needed name is
missing.

| Name | Contents | Used by | Image |
|-|-|-|-|
| `ptm-python` | Python 3.13.18, pridepy 0.0.16 (`pixi.lock`, environment `default`) | DOWNLOAD_ACCESSION, SUMMARISE_RAWMETA, TARGET_REPORT | `oras://docker.io/bradlem9/ptm-python:1c1d12cb2db674f7` |

The recipe each image was built from is in `.singularity/recipes/<name>.def`.

## Pull limits

Docker Hub limits pulls per 6 hours (100 per IP address without an account,
200 with a free account). Because images are cached per project directory, a
pipeline run normally pulls each image only once.

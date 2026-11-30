# Containers

Every pipeline process runs in a Singularity image pinned to an exact tag.
Images are pulled automatically on first use and kept in the project's
Singularity cache (`.singularity/images/` in the launch directory), so each
image is downloaded once per project directory. Running the pipeline needs no
account with any container service.

## Images used by the pipeline

| Process | Image |
|-|-|
| DOWNLOAD_FILE | `quay.io/biocontainers/pridepy:0.0.16--pyhdfd78af_0` |
| RAW_METADATA | `quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1` |
| SUMMARISE_RAWMETA | `quay.io/biocontainers/pyteomics:4.7.5--pyh7e72e81_0` |

## Images published for this pipeline

Images made for this pipeline are public ORAS artifacts on Docker Hub, one
repository per image, pulled as `oras://docker.io/bradlem9/<name>:<tag>`.
Pulling them needs a Singularity version that supports `oras://` URIs.
The authoritative list, with the exact tag of each image, is
[`containers.tsv`](containers.tsv).

| Name | Contents | Planned use | Image |
|-|-|-|-|
| `ptm-python` | Python 3.13.18, pridepy 0.0.16 (`pixi.lock`, environment `default`) | DOWNLOAD_FILE, SUMMARISE_RAWMETA | not yet published |

The recipe each image was built from is in `.singularity/recipes/<name>.def`.

## Pull limits

Docker Hub limits pulls per 6 hours (100 per IP address without an account,
200 with a free account). Because images are cached per project directory, a
pipeline run normally pulls each image only once.

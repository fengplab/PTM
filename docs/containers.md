# Containers

Every pipeline process runs in a Singularity image pinned to an exact tag.
Images that no public registry provides are built from the recipes in
`.singularity/recipes/` with [Wave](https://docs.seqera.io/wave) and published
as public ORAS artifacts on Docker Hub, one repository per image
(`docker.io/bradlem9/<recipe name>`). Pipeline runs pull them with
`oras://` URIs; Wave is not used at run time, so running the pipeline needs no
Seqera account.

## Published images

`docs/containers.tsv` is the record, written by `scripts/build_containers.sh`:
one row per recipe with the published image URI, the SHA-256 of the recipe it
was built from, the build time (UTC) and the Wave CLI version.

| Recipe | Used by | Image |
|-|-|-|
| `ptm-python` | DOWNLOAD_FILE, SUMMARISE_RAWMETA (planned) | not yet published |

Until a recipe's image is published, the processes keep their current
biocontainers.

## When to rebuild

Rebuild an image whenever its recipe changes. For recipes built from the pixi
environment (`ptm-python`), that includes any change to `pixi.toml` or
`pixi.lock`: the recipe pins both files by commit and SHA-256, so the pins must
be updated first (the test `test_real_recipes_pin_current_pixi_files` fails
until they are). To see what needs a rebuild:

```bash
bash scripts/build_containers.sh --check
```

`--check` reports each recipe as `UP TO DATE`, `REBUILD` (recipe changed since
the recorded build), `NOT BUILT`, or `STALE PIN` (recipe pins outdated pixi
files), and exits 1 if any image is out of date.

## How to build

On the image build platform, from a clone of this repository, with the Wave CLI
installed, `TOWER_ACCESS_TOKEN` set to a Seqera Platform access token (free
Cloud Basic account) and Docker Hub credentials for `docker.io/bradlem9` stored
in Seqera Platform:

```bash
bash scripts/build_containers.sh --list              # available recipes
bash scripts/build_containers.sh ptm-python          # build selected recipes
bash scripts/build_containers.sh                     # build all recipes
bash scripts/build_containers.sh --dry-run ptm-python  # show the wave command only
```

Each recipe is built with
`wave -f <recipe>.def --singularity --freeze --build-repo docker.io/bradlem9/<name> --await`.
The script writes the published URI to `docs/containers.tsv` and a log to
`logs/build_containers_<UTC timestamp>.log`. Then:

1. Make the new Docker Hub repository public if it is new.
2. Commit `docs/containers.tsv`.
3. Update the `container` line of each process that uses the image to the new
   `oras://` URI.

## Limits of the free tiers

- Wave with an access token: 250 builds per hour (25 per day without one).
- Docker Hub free account: unlimited public repositories, up to one private.
  Pulls are rate-limited per 6 hours (100 anonymous per IP, 200 authenticated);
  the per-project Singularity cache means each image is pulled once per project
  directory.

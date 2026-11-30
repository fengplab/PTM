#!/bin/bash
#SBATCH --job-name=ptm_nf
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Nextflow head job. Submit from the project directory on BeeGFS:
#   mkdir -p logs        # once: Slurm does not create the --output directory
#   sbatch run_slurm.sh <samplesheet.csv> <batch name>
# stdout and stderr of this job go to logs/<job name>_<job id>.log; the Nextflow
# log goes to logs/nextflow_<batch>.log.
# Each batch gets its own work directory (work_<batch>) so it can be removed
# on its own once its outputs are published to NFS.
set -euo pipefail
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Launch from BeeGFS, not NFS (no file locking)" >&2; exit 1 ;;
esac
if [ "$#" -ne 2 ]; then
    echo "usage: sbatch run_slurm.sh <samplesheet.csv> <batch name>" >&2
    exit 1
fi
SAMPLESHEET="$1"
BATCH="$2"
module load nextflow singularity
export SINGULARITY_CACHEDIR="$PWD/.singularity/cache"
nextflow -log "logs/nextflow_${BATCH}.log" run main.nf -profile slurm \
    -params-file conf/params_cluster.yaml \
    --samplesheet "$SAMPLESHEET" \
    --batch "$BATCH" \
    -work-dir "work_${BATCH}" \
    -resume

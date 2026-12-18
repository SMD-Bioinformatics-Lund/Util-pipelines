#!/bin/bash
#SBATCH --job-name=sv-call
#SBATCH --output=slurm_logs/%x-%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --partition=grace-low

set -euo pipefail

# Optional limit on queued and running SV calling tasks. Leave unset for Nextflow defaults.
# export UTIL_PIPELINES_MAX_JOBS=6

# Adjust module names for your cluster.
module load Java/17.0.6
module load singularity/3.8.0
module load nextflow/25.10.0

cd "${SLURM_SUBMIT_DIR:-$PWD}"
repo_dir=${UTIL_PIPELINES_DIR:-"$PWD/util_pipelines"}
input_csv=${1:-samples.csv}
outdir=${2:-results/sv-call}
work_dir=${NXF_WORK:-"$PWD/work/sv-call"}

exec nextflow run "$repo_dir/pipelines/sv-call" \
    -profile slurm,singularity -work-dir "$work_dir" -resume \
    --input "$input_csv" --outdir "$outdir" "${@:3}"

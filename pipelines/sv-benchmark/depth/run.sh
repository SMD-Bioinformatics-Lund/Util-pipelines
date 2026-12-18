#!/bin/bash
#SBATCH --job-name=sv-depth
#SBATCH --output=sv-depth-%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --partition=grace-low
set -euo pipefail

here=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
# Slurm runs a copy from its spool. Accept a checkout in the project or the checkout itself.
if [[ ! -f "$here/run.py" ]]; then
    cd "${SLURM_SUBMIT_DIR:?Submit from the project or util_pipelines directory}"
    repo=${UTIL_PIPELINES_DIR:-"$PWD/util_pipelines"}
    if [[ -z "${UTIL_PIPELINES_DIR:-}" && -f "$PWD/pipelines/sv-benchmark/depth/run.py" ]]; then
        repo=$PWD
    fi
    here="$repo/pipelines/sv-benchmark/depth"
    if [[ ! -f "$here/run.py" ]]; then
        echo 'Set UTIL_PIPELINES_DIR to the util_pipelines checkout before submitting.' >&2
        exit 1
    fi
fi

if [[ -n "${SLURM_JOB_ID:-}" && "${SV_BENCHMARK_MODULES:-1}" == 1 ]]; then
    module load Java/17.0.6
    module load singularity/3.8.0
    module load nextflow/25.10.0
fi
exec python3 -B "$here/run.py" "$@"

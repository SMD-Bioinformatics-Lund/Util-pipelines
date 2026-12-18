#!/bin/bash
#SBATCH --job-name=sv-depth
#SBATCH --output=slurm_logs/%x-%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --partition=grace-low
set -euo pipefail

# Optional limit on queued and running SV calling tasks. Leave unset for Nextflow defaults.
# export UTIL_PIPELINES_MAX_JOBS=6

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

load_modules=0
if [[ -n "${SLURM_JOB_ID:-}" && "${SV_BENCHMARK_MODULES:-1}" == 1 ]]; then
    load_modules=1
    module load Java/17.0.6
    module load singularity/3.8.0
    module load nextflow/25.10.0
fi

# The driver starts Nextflow on the submission host. Its interpreter must also
# work from the separate launch directories used by the OLWGS model resolver.
find_depth_python() {
    local candidate
    for candidate in "$@"; do
        if "$candidate" -B -c 'import sys; sys.version_info >= (3, 8) or sys.exit(1); print(sys.executable)' 2>/dev/null; then
            return 0
        fi
    done
    return 1
}

if [[ -n "${UTIL_PIPELINES_PYTHON:-}" ]]; then
    python_bin=$(find_depth_python "$UTIL_PIPELINES_PYTHON") || {
        echo 'UTIL_PIPELINES_PYTHON must point to a Python 3.8 or later executable.' >&2
        exit 1
    }
elif ! python_bin=$(find_depth_python python3 python); then
    if (( load_modules )); then
        if ! module load GCCcore/12.3.0 || ! module load Python/3.11.3; then
            module load Python || echo 'Could not load a default Python module.' >&2
        fi
    fi
    python_bin=$(find_depth_python python3 python) || {
        echo 'sv-depth needs Python 3.8+. Load Python or export UTIL_PIPELINES_PYTHON=/path/to/python before submitting.' >&2
        exit 1
    }
fi
export UTIL_PIPELINES_PYTHON="$python_bin"
exec "$python_bin" -B "$here/run.py" "$@"

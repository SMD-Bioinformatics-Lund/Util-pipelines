#!/bin/bash
#SBATCH --job-name=sv-clinical-eval
#SBATCH --output=slurm_logs/%x-%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --partition=grace-low

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
repo_dir=${UTIL_PIPELINES_DIR:-"$PWD/util_pipelines"}

if (( $# < 4 )); then
    echo "Usage: $0 candidates CALLS.csv WINDOWS.csv OUTDIR" >&2
    echo "       $0 report ANNOT_DIR REVIEWED.csv OUTDIR [K ...]" >&2
    exit 2
fi
mode=$1
source_path=$2
targets=$3
outdir=$4
shift 4
case "$mode" in
    candidates)
        if (( $# )); then
            echo "The candidates step takes a calls sheet, windows sheet and output directory." >&2
            exit 2
        fi
        exec python3 "$repo_dir/bin/sv-clinical-candidates.py" \
            --calls "$source_path" --windows "$targets" --outdir "$outdir"
        ;;
    report)
        if (( $# == 0 )); then set -- 10 50 100; fi
        for k in "$@"; do
            if [[ ! $k =~ ^[1-9][0-9]*$ ]]; then
                echo "Review budgets must be positive integers." >&2
                exit 2
            fi
        done
        for k in "$@"; do
            python3 "$repo_dir/bin/sv-rank-attribution.py" \
                --annot "$source_path" --targets "$targets" --outdir "$outdir/k$k" --top-k "$k"
        done
        ;;
    *)
        echo "Choose candidates or report." >&2
        exit 2
        ;;
esac

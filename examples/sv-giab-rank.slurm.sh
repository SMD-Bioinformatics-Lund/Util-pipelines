#!/bin/bash
#SBATCH --job-name=sv-giab-rank
#SBATCH --output=slurm_logs/%x-%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --partition=grace-low

set -euo pipefail

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S %z')" "$*"
}

report_failure() {
    local status=$?
    if (( status != 0 )); then
        log "Failed during $stage (exit $status)." >&2
    fi
}

stage="startup"
trap report_failure EXIT
log "HG002 launcher started (job ${SLURM_JOB_ID:-local})."

cd "${SLURM_SUBMIT_DIR:-$PWD}"
if (( $# < 2 )); then
    echo "Usage: $0 MERGED.csv OUTDIR [--label LABEL] [--fasta FASTA] [--resources JSON]" >&2
    echo "       [--rank-models JSON] [--truth_vcf VCF] [--truth_bed BED] [--reuse-annot OUTDIR] [--reuse-benchmark OUTDIR]" >&2
    exit 2
fi
repo_dir=$(realpath "${UTIL_PIPELINES_DIR:-$PWD/util_pipelines}")
report_script="$repo_dir/bin/sv-giab-rank-report.py"
sheet=$(realpath "$1")
outdir=$(realpath -m "$2")
work_dir=$(realpath -m "${NXF_WORK:-$PWD/work/sv-giab-rank}")
shift 2
annot_dir="$outdir/annotation"
bench_dir="$outdir/benchmark"
run_annot=1
run_bench=1
selection=()
shared=()
annotation=()
benchmark=()
rank_models=lund,stockholm
while (( $# )); do
    if (( $# < 2 )); then echo "Missing value for $1" >&2; exit 2; fi
    case "$1" in
        --label) selection+=(--label "$2") ;;
        --fasta|-c) shared+=("$1" "$(realpath "$2")") ;;
        --resources) annotation+=("$1" "$(realpath "$2")") ;;
        --rank-models) rank_models=$(realpath "$2"); selection+=(--rank-models "$rank_models") ;;
        --truth_vcf|--truth_bed|--regions) benchmark+=("$1" "$(realpath "$2")") ;;
        --reuse-annot) annot_dir=$(realpath "$2"); run_annot=0; selection+=(--reuse-annot) ;;
        --reuse-benchmark) bench_dir=$(realpath "$2"); run_bench=0; selection+=(--reuse-benchmark) ;;
        *) echo "Unknown GIAB rank option: $1" >&2; exit 2 ;;
    esac
    shift 2
done

log "Report script $report_script"
if checksum=$(sha256sum "$report_script" 2>/dev/null); then
    log "Report script SHA-256 ${checksum%% *}"
fi

if (( run_annot || run_bench )); then
    stage="workflow environment setup"
    log "Loading the Nextflow and Singularity environment."
    module load Java/17.0.6
    module load singularity/3.8.0
    module load nextflow/25.10.0
fi

stage="Python runtime setup"
python=("${UTIL_PIPELINES_PYTHON:-python3}")
if ! "${python[@]}" -c 'import sys; sys.exit(sys.version_info < (3, 10))' >/dev/null 2>&1; then
    if [[ -n "${UTIL_PIPELINES_PYTHON:-}" ]]; then
        echo 'UTIL_PIPELINES_PYTHON must point to a Python 3.10 or later executable.' >&2
        exit 1
    fi
    if ! command -v singularity >/dev/null; then
        module load singularity/3.8.0
    fi
    image_tag=pysam:0.24.1--py312hf5ad864_0
    cache_dir=${NXF_SINGULARITY_CACHEDIR:-/fs2/jakob/containers}
    image="$cache_dir/quay.io-biocontainers-${image_tag/:/-}.img"
    if [[ ! -r "$image" ]]; then
        image="docker://quay.io/biocontainers/$image_tag"
    fi
    mkdir -p "$outdir"
    binds=()
    for path in /fs1 /fs2 "$repo_dir" "$(dirname "$sheet")" "$outdir" "$annot_dir" "$bench_dir"; do
        if [[ -d "$path" ]]; then binds+=(--bind "$path"); fi
    done
    if [[ -f "$rank_models" ]]; then binds+=(--bind "$(dirname "$rank_models")"); fi
    python=(singularity exec ${binds[@]+"${binds[@]}"} "$image" python)
    log "Using Python from Singularity image $image"
else
    log "Using host Python."
fi

stage="HG002 input preparation"
log "Selecting public HG002 callsets and checking their inputs."
# Bash before 4.4 treats an empty array as unset under set -u.
"${python[@]}" "$repo_dir/bin/sv-giab-rank-inputs.py" --input "$sheet" --outdir "$outdir" \
    --annot "$annot_dir" --benchmark "$bench_dir" ${selection[@]+"${selection[@]}"}

if (( run_annot )); then
    stage="annotation and ranking"
    log "Running annotation and ranking in $annot_dir"
    mkdir -p "$outdir/launch/annotation"
    (
        cd "$outdir/launch/annotation"
        nextflow run "$repo_dir/pipelines/sv-annotate" -profile slurm,singularity \
            -work-dir "$work_dir/annotation" -resume --input "$outdir/queries.csv" --outdir "$annot_dir" \
            --rank_models "$rank_models" ${shared[@]+"${shared[@]}"} ${annotation[@]+"${annotation[@]}"}
    )
else
    log "Reusing annotation and ranking from $annot_dir"
fi
if (( run_bench )); then
    stage="GIAB benchmarking"
    log "Running GIAB benchmarking in $bench_dir"
    mkdir -p "$outdir/launch/benchmark"
    (
        cd "$outdir/launch/benchmark"
        nextflow run "$repo_dir/pipelines/sv-benchmark" -profile slurm,singularity \
            -work-dir "$work_dir/benchmark" -resume --input "$outdir/queries.csv" --outdir "$bench_dir" \
            ${shared[@]+"${shared[@]}"} ${benchmark[@]+"${benchmark[@]}"}
    )
else
    log "Reusing GIAB benchmark results from $bench_dir"
fi
stage="GIAB rank report"
log "Joining benchmark decisions to rank scores."
"${python[@]}" "$report_script" \
    --input "$outdir/ranks.csv" --outdir "$outdir/report" --top-k 50
for k in 10 50 100; do
    stage="category effects at top $k"
    log "Writing category effects for the top $k review slots."
    "${python[@]}" "$repo_dir/bin/sv-rank-attribution.py" --giab-alleles "$outdir/report/giab_rank_alleles.tsv" \
        --outdir "$outdir/report/k$k" --top-k "$k"
done
log "Completed. Report files are in $outdir/report"

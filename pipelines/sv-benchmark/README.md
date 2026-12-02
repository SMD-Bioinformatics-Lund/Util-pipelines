# GIAB SV benchmarking

Compare SV callsets with GIAB truth using Truvari 5.5.0. The output includes precision, recall, F1, and the original Truvari match files.

## Input

Combine the individual and merged outputs from [SV calling](../sv-call/) into one CSV. Run this from the project directory containing `util_pipelines/`.

```bash
python3 util_pipelines/bin/sv-benchmark-samplesheet.py \
    results/sv-call/callsets.csv results/sv-call/samplesheet.csv > benchmark.csv
```

You can also fill in the [example CSV](assets/samplesheet.csv). Each row describes one coordinate-sorted single-sample VCF, and `sample` must match its header. Use the same `label` for different callers on the same input and a distinct `caller` for each one. The `label` defaults to `sample`. With no `caller`, each label must be unique. `technology` is optional and appears in the metrics table when supplied.

```csv
sample,label,caller,vcf,technology
HG002,HG002-30x-sr,manta,calls/manta.vcf.gz,shortread
HG002,HG002-30x-sr,tiddit,calls/tiddit.vcf.gz,shortread
HG002,HG002-30x-sr,merged,calls/merged.vcf.gz,shortread
```

Use a single-sample GIAB truth VCF and its matching confident-region BED. Every query should be from the same individual as the truth set and use the same reference FASTA. Provide the uncompressed FASTA with its adjacent `.fai`. [NIST GIAB benchmarks](https://www.nist.gov/programs-projects/genome-bottle)

## Run

```bash
nextflow run pipelines/sv-benchmark -profile slurm,singularity \
    --input benchmark.csv --fasta refs/GRCh38.fa \
    --truth_vcf refs/HG002.GIAB.sv.vcf.gz --truth_bed refs/HG002.GIAB.sv.bed \
    --outdir results/sv-benchmark
```

Submit from the project directory containing the `util_pipelines/` checkout. This example uses the shared GRCh38 FASTA and HG002 v5.0q truth pair. [Shared reference config](../../conf/references.config) · [Slurm launch script](../../examples/sv-benchmark.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-benchmark.slurm.sh \
    benchmark.csv results/sv-benchmark
```

For a targeted or partial-genome run, use `--regions assay.bed` to intersect the assayed territory with GIAB confident regions. The benchmark covers biallelic sequence-resolved insertions and deletions of 50–50,000 bp with an alternate genotype, PASS or unfiltered status, and a REF span inside that territory. Matching uses a 2 kb reference distance, 0.7 minimum sequence and size similarity, and Truvari's allele-count-aware mode. [Truvari bench](https://github.com/ACEnglish/truvari/wiki/bench)

Add `--refine` to report additional POA-refined metrics for candidate regions that Truvari can harmonize.

## Type and length breakdown

`metrics_by_type_size.tsv` summarizes the saved match decisions using Truvari's size bins. Filter to `size_bin=ALL` for totals by type or `svtype=ALL` for totals by size. Rows with a specific type and size give the joint breakdown. Precision uses the query variant's type and size, and recall uses the truth variant's type and size, so a match can contribute to different bins on each side. The table covers the same eligible variants as the overall scores and includes refined decisions when available.

## Depth versus F1

Add `--coverage_csv results/downsample/coverage.csv` to the benchmark command. The report joins on the callset `label` carried through from [downsampling](../downsample/). A custom coverage CSV needs `label,achieved_depth`, with depth in x coverage and one row per benchmark label. The plot shows individual replicates and uses separate markers for bench and refined F1.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `metrics.tsv` | One row per callset and stage, with caller, technology, precision, recall, F1, and TP/FP/FN counts. Undefined metrics are blank. |
| `metrics_by_type_size.tsv` | Precision, recall, F1, and TP/FP/FN counts by SV type and size bin. |
| `callsets/<caller>/<label>/` | Native Truvari output in `benchmark/`, eligibility counts in `assessment.json`, and benchmark territory in `effective.bed`. Rows without a caller use `samples/<label>/`. |
| `depth_vs_f1.tsv`, `depth_vs_f1.svg` | Joined metrics and achieved depth, plus a plot. Emitted with `--coverage_csv`. |

The TSV computes precision and recall from the native counts and uses Truvari's F1, which can be blank when there are no matches. For an empty query with eligible truth variants, recall is zero and precision and F1 are blank.

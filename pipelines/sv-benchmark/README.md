# GIAB SV benchmarking

Compare SV callsets with GIAB truth using Truvari 5.5.0. The output includes precision, recall, F1, and the original Truvari match files.

## Input

Copy the [example CSV](assets/samplesheet.csv) or use the published CSV from [SV calling](../sv-call/). Provide one coordinate-sorted single-sample VCF per row. `sample` must match the query VCF header. Provide a unique `label` when comparing several callsets from the same sample.

```csv
sample,vcf,label
HG002,calls/HG002-30x.vcf.gz,HG002-30x
HG002,calls/HG002-15x.vcf.gz,HG002-15x
```

Use a single-sample GIAB truth VCF and its matching confident-region BED. Every query should be from the same individual as the truth set and use the same reference FASTA. Provide the uncompressed FASTA with its adjacent `.fai`. [NIST GIAB benchmarks](https://www.nist.gov/programs-projects/genome-bottle)

## Run

```bash
nextflow run pipelines/sv-benchmark -profile slurm,singularity \
    --input samples.csv --fasta refs/GRCh38.fa \
    --truth_vcf refs/HG002.GIAB.sv.vcf.gz --truth_bed refs/HG002.GIAB.sv.bed \
    --outdir results/sv-benchmark
```

Submit from the project directory containing the `util_pipelines/` checkout. This example uses the calling output and the shared FASTA. [Slurm launch script](../../examples/sv-benchmark.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-benchmark.slurm.sh \
    results/sv-call/samplesheet.csv results/sv-benchmark \
    --truth_vcf refs/HG002.GIAB.sv.vcf.gz --truth_bed refs/HG002.GIAB.sv.bed
```

For a targeted or partial-genome run, use `--regions assay.bed` to intersect the assayed territory with GIAB confident regions. The benchmark covers biallelic sequence-resolved insertions and deletions of 50–50,000 bp with an alternate genotype, PASS or unfiltered status, and a REF span inside that territory. Matching uses a 2 kb reference distance, 0.7 minimum sequence and size similarity, and Truvari's allele-count-aware mode. [Truvari bench](https://github.com/ACEnglish/truvari/wiki/bench)

Add `--refine` to report additional POA-refined metrics for candidate regions that Truvari can harmonize.

## Depth versus F1

Add `--coverage_csv results/downsample/coverage.csv` to the benchmark command. The report joins on the callset `label` carried through from [downsampling](../downsample/). A custom coverage CSV needs `label,achieved_depth`, with depth in x coverage and one row per benchmark label. The plot shows individual replicates and uses separate markers for bench and refined F1.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `metrics.tsv` | Precision, recall, F1, and TP/FP/FN counts per callset and stage. Undefined metrics are blank. |
| `samples/<label>/benchmark/` | Native summary, parameters, and indexed Truvari TP/FP/FN VCFs. |
| `samples/<label>/effective.bed` | Benchmark territory after applying the supplied BEDs. |
| `samples/<label>/assessment.json` | Eligibility counts and refinement status. |
| `depth_vs_f1.tsv`, `depth_vs_f1.svg` | Joined metrics and achieved depth, plus a plot. Emitted with `--coverage_csv`. |

The TSV computes precision and recall separately from the native counts. For an empty query with eligible truth variants, recall is zero and precision and F1 are blank.

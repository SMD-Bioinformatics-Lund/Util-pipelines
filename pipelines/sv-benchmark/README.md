# GIAB SV benchmarking

Compare SV callsets with GIAB truth using Truvari 5.5.0. The output includes precision, recall, F1, and the original Truvari match files.

**Starting from BAMs?** The [depth benchmark](depth/README.md) runs optional downsampling, SV calling, merging and this workflow in one command. It accepts both source BAMs and existing downsampled BAM samplesheets.

## Input

Combine the individual and merged outputs from [SV calling](../sv-call/) into one CSV. Run this from the project directory containing `util_pipelines/`.

```bash
python3 util_pipelines/bin/sv-benchmark-samplesheet.py \
    results/sv-call/callsets.csv results/sv-call/samplesheet.csv > benchmark.csv
```

You can also fill in the [example CSV](assets/samplesheet.csv). Each row describes one coordinate-sorted single-sample VCF, and `sample` must match its header. Use the same `label` for different callers on the same input. The `label` defaults to `sample`. Each combination of `label`, `caller` and optional `settings` must be unique. `technology` appears in the metrics table when supplied.

```csv
sample,label,caller,vcf,technology
HG002,HG002-30x-sr,manta,calls/manta.vcf.gz,shortread
HG002,HG002-30x-sr,tiddit,calls/tiddit.vcf.gz,shortread
HG002,HG002-30x-sr,merged,calls/merged.vcf.gz,shortread
```

Use a single-sample GIAB truth VCF and its matching confident-region BED. Every query should be from the same individual as the truth set and use the same reference FASTA. Provide the uncompressed FASTA with its adjacent `.fai`. [NIST GIAB benchmarks](https://www.nist.gov/programs-projects/genome-bottle)

Both benchmarking and [SV annotation](../sv-annotate/) preserve existing unique query VCF IDs and assign deterministic IDs when the original ID is missing or repeated. Each publishes a `query_ids.tsv` mapping and `query_identity.json` checksum. The ID check runs before filtering and symbolic deletion resolution.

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

For a targeted or partial-genome run, use `--regions assay.bed` to intersect the assay with GIAB confident regions. The benchmark covers biallelic insertions and deletions of 50–50,000 bp with an alternate genotype, PASS or unfiltered status, and a reference span inside that territory. Insertions require explicit sequence. Symbolic `<DEL>` records with a valid `END` are resolved against the run reference. Matching uses a 2 kb reference distance, 0.7 minimum sequence and size similarity, and Truvari's allele-count-aware mode. [Truvari bench](https://github.com/ACEnglish/truvari/wiki/bench)

Add `--refine` to report additional POA-refined metrics for candidate regions that Truvari can harmonize.

## Compare caller settings

Use the `callsets.csv` from each [labelled calling run](../sv-call/#reuse-caller-settings) to compare the same callers at the same depths.

```bash
python3 util_pipelines/bin/sv-benchmark-samplesheet.py \
    results/baseline/callsets.csv results/tuned/callsets.csv > benchmark.csv
```

Include each run's `samplesheet.csv` for merged VCFs, or use those sheets for single-caller runs. For an existing CSV, you can fill in the `settings` column by hand. Benchmarking writes separate scores, bars, and precision–recall series for each settings value. Their native results are under `settings/<settings>/`.

## Type and length breakdown

`metrics_by_type_size.tsv` summarizes the saved match decisions using Truvari's size bins. Filter to `size_bin=ALL` for totals by type or `svtype=ALL` for totals by size. Rows with a specific type and size give the joint breakdown. Precision uses the query variant's type and size, and recall uses the truth variant's type and size, so a match can contribute to different bins on each side. The table covers the same eligible variants as the overall scores and includes refined decisions when available.

## Plots

The benchmark writes grouped precision, recall and F1 bars, plus a precision–recall plot by technology and stage. Add `--coverage_csv results/downsample/coverage.csv` to connect points in order of achieved depth and generate the depth-versus-F1 report. A custom coverage CSV needs `label,achieved_depth`, with one row per benchmark label. Optional `source_label` and `seed` columns from [downsampling](../downsample/) keep separate depth series. Use `--plots false` to skip the bar and precision–recall plots.

## GIAB genomic stratification

Add `--giab_stratify true` to score genomic strata from the saved match decisions. The default v3.6 GRCh38 tracks are tandem repeats and homopolymers (`repeat`) and segmental duplications (`segdup`). Set their directory in the shared config or with `--giab_strata_dir`. Use `--giab_strata strata.csv` to select other tracks. BED paths can be relative to the CSV and can be plain or gzip-compressed. [GIAB stratifications](https://github.com/genome-in-a-bottle/genome-stratifications)

```csv
stratum,bed
repeat,refs/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz
segdup,refs/GRCh38_segdups.bed.gz
```

A call contributes to each stratum that overlaps its reference span or insertion anchor. Precision uses query calls and recall uses truth calls. Strata can overlap.

## Compare rank scores

For the HG002 Lund/Stockholm comparison, one Slurm launcher prepares a public HG002 sheet, runs paired annotation and primary Truvari benchmarking on the same frozen VCFs, then writes the rank and category-removal reports. Start with the **merged** output sheet. If starting with BAMs, run [SV calling](../sv-call/README.md) first.

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-giab-rank.slurm.sh \
    results/sv-call/samplesheet.csv results/giab-ranks
```

The launcher selects the public HG002 aliases `HG002`, `NA24385`, `NA24385-topup` and `GIAB-NA24385-251219` case-insensitively. Each VCF must have exactly the sample name in its CSV row. The selection preserves sex, technology and settings. If using a mixed sheet, run this selection on Hopper. For HG002 inheritance comparisons include sex `1` or `M` on the calling sheet for both technologies. Add `--label LABEL` once per desired callset. The cluster defaults provide the shared GRCh38 reference and matched v5.0q truth VCF/BED. Pass `--fasta` for the calling reference override, `--resources` for a different annotation snapshot, or `--truth_vcf` and `--truth_bed` for a different truth pair. Annotation and benchmarking have separate launch and work directories for retries.

Pass `--rank-models util_pipelines/pipelines/sv-annotate/assets/rank-models.comparison.json` to score the controlled HiFi and short-read comparisons in the same run. The rank report includes every label in that JSON. The launcher defaults to the historical Lund and native Stockholm presets when this option is omitted. [Comparison definitions](../sv-annotate/README.md#compare-models-on-the-same-calls)

The launcher uses host Python 3.10 or later for input selection and reporting. If it is unavailable in the batch environment, it uses the pipeline's Python 3.12 Singularity image, preferring the Nextflow image cache. Set `UTIL_PIPELINES_PYTHON` to select a specific Python executable.

The Slurm log shows the job ID, report script path and checksum, stages run or reused, and the final report directory. A failed stage is logged with its exit code. This also applies when both workflows are reused.

To skip a completed stage, pass `--reuse-annot /path/to/paired-annotation`, `--reuse-benchmark /path/to/benchmark-output`, or both. Supply the output root. For historical decisions without a query digest, establish the exact frozen input independently. The report reconciles query IDs, alleles and Truvari counts. If the original input or merge settings changed, benchmark the selected VCF afresh. Results are in `report/giab_rank_{alleles,summary,comparisons}.tsv` at K=50 and `report/k{10,50,100}/giab_category_effects.tsv`. The latter counts TP, FP and unassessed calls after omitting each category and reranking the full callset. [HG002 launcher](../../examples/sv-giab-rank.slurm.sh)

For reuse, also verify the original reference, sex, model/resource snapshots and truth VCF/BED appropriate to that stage. If old decision IDs fail to reconcile, run a fresh benchmark on the frozen merged input.

### Report from a custom manifest

Run the report after benchmarking and ranking the same frozen query VCF. Pass a CSV with one row per callset and model. All paths resolve relative to the CSV. The benchmark path points to the directory containing Truvari's `summary.json` and query-side VCFs. `technology`, `caller` and `settings` are optional callset metadata.

```csv
callset,technology,caller,settings,query_vcf,benchmark,model,ranked_tsv
HG002,hifi,merged,,calls/merged.vcf.gz,bench/callsets/merged/HG002/benchmark,lund,annot/samples/HG002/models/lund/ranked.tsv
HG002,hifi,merged,,calls/merged.vcf.gz,bench/callsets/merged/HG002/benchmark,stockholm,annot/samples/HG002/models/stockholm/ranked.tsv
```

```bash
python3 bin/sv-giab-rank-report.py --input giab-ranks.csv --outdir results/giab-ranks --top-k 50
```

The report checks the query checksums when available and reconciles TP and FP counts to Truvari's primary `bench` summary. It works with a single model and can reuse the saved benchmark for subsequent comparisons.

| Report | Contents |
| --- | --- |
| `giab_rank_alleles.tsv` | Query-side TP, FP or unassessed label, per-allele scores, named contributions and tie-aware rank intervals. Missing scores have blank rank fields. |
| `giab_rank_summary.tsv` | Counts, score percentiles and definite and possible top-K counts by callset, SV type, size and benchmark outcome. The top-K position is within the whole ranked callset for each model. |
| `giab_rank_comparisons.tsv` | Pairwise top-K overlap on alleles scored by both models. Possible overlap includes every candidate tied at the cutoff. |

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `metrics.tsv` | One row per callset and stage, with caller, technology, precision, recall, F1, and TP/FP/FN counts. Undefined metrics are blank. |
| `metrics_by_type_size.tsv` | Precision, recall, F1, and TP/FP/FN counts by SV type and size bin. |
| `callsets/<caller>/<label>/` | Native Truvari output in `benchmark/`, eligibility and symbolic deletion counts in `assessment.json`, and benchmark territory in `effective.bed`. Rows without a caller use `samples/<label>/`. |
| `metric_bars.svg`, `precision_recall.svg` | Score bars and precision–recall plots. |
| `depth_vs_f1.tsv`, `depth_vs_f1.svg` | Joined metrics and achieved depth, plus a plot. Emitted with `--coverage_csv`. |
| `metrics_by_giab_stratum.tsv` | Counts and scores by genomic track. Emitted with `--giab_stratify true`. |

The TSV computes precision and recall from the native counts and uses Truvari's F1, which can be blank when there are no matches. For an empty query with eligible truth variants, recall is zero and precision and F1 are blank.

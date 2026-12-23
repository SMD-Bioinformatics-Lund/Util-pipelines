# Benchmark SV calls by depth

Truvari compares individual callers and their SVDB merge against **HG002 GIAB v5.0q on GRCh38** for each technology and depth.

## Run on Hopper

Use your `bams.csv` or edit the [CSV template](bams.csv). Each coordinate-sorted, downsampled BAM needs a unique label and a `sample` matching its read-group `SM`. Paths can be relative to the CSV.

Use `illuminax` for **NovaSeq X** or `illumina` for **NovaSeq 6000**. Set `--sr-platform` or fill in `platform` on each short-read CSV row.

Submit from the directory containing `util_pipelines/` and `bams.csv`. Choose a fresh `--outdir`.

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-depth.slurm.sh \
    --samplesheet bams.csv --types lr,sr \
    --depths 20,25,30 --sr-platform illuminax \
    --outdir results/hg002-depth
```

To preview, replace `sbatch` with `bash` and append `--dry-run`.

GATK runs one job per model shard in parallel after counting and ploidy estimation. Three depths with seven shards give 21 shard jobs. Nextflow and Slurm control concurrency. To cap all SV calling at six queued or running tasks, replace `sbatch` with `UTIL_PIPELINES_MAX_JOBS=6 sbatch`.

## Read the results

**`results/hg002-depth/metrics.tsv`** gives precision, recall and F1 by depth, technology and callset. `ALL` combines deletions (`DEL`) and sequence-resolved insertions (`INS`) of 50–50,000 bp. Duplications are excluded, so only deletions count for GATK gCNV.

Add `--refine` to a new run to compare Truvari scores before and after refinement. The depth, length and region tables then include a `stage` column. Each callset has `bench` rows and, when Truvari can refine candidate regions, `refine` rows. Without the flag, the tables keep their original columns and include only the initial scores.

Use a fresh `--outdir` when adding `--refine` to a previous command. To rebuild tables from a run that already used refinement, pass `--report-only RUN --refine --outdir NEW_DIR`. This reads saved decisions without launching Nextflow.

Follow `slurm_logs/sv-depth-<jobid>.log`. If a stage fails after `run.json` appears, resubmit with `--resume`.

## Common changes

| Goal | Change to the command |
| --- | --- |
| HiFi only | Use `--types lr` and omit `--sr-platform` |
| Downsample source BAMs | Replace `--samplesheet bams.csv --types lr,sr` with `--lr-bam hifi.bam --sr-bam sr.bam`. Both BAMs must exceed the highest target |
| Choose callers | Edit the defaults `--lr-callers sawfish,sniffles2` and `--sr-callers manta,tiddit,gatk`. Order sets SVDB priority |
| Skip GATK | Use `--sr-callers manta,tiddit` and omit `--sr-platform` |
| Change merging | Set `--lr-merge` or `--sr-merge` to `svdb`, `truvari`, `both` or `none`. `--merged-only` skips individual scores |
| Compare original and refined scores | Add `--refine` to run Truvari refinement for individual and merged callsets |
| Split by length | `--by-length` writes `length_groups.tsv` |
| Inside vs. outside genes | `--gene-bed genes=genes.bed` writes `regions.tsv` |

For all options, run `bash util_pipelines/examples/sv-depth.slurm.sh --help`.

## Tools and versions

![Workflow with tool versions for downsampling, calling, merging and Truvari benchmarking](workflow.svg)

Check `tools.tsv` for container images and `commands.log` for Nextflow commands.

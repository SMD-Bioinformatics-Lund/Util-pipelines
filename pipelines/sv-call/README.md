# SV calling

Call singleton SVs from coordinate-sorted PacBio HiFi and paired-end short-read BAMs.

| Technology | BAM type | Default callers and merge priority | Additional callers |
| --- | --- | --- | --- |
| `hifi` (default) | PacBio HiFi | Sawfish 2.3.1, Sniffles2 2.8.0 | |
| `shortread` | Paired-end short reads | Manta 1.6.0, TIDDIT 3.9.7 | GATK gCNV 4.6.2.0 |

## Input

Copy the [example CSV](assets/samplesheet.csv). The pipeline indexes each BAM for you.

```csv
sample,label,type,bam,sex
HG002,HG002_15x_seed37_lr,lr,reads/lr/HG002_15x_seed37.bam,1
HG002,HG002_15x_seed37_sr,sr,reads/sr/HG002_15x_seed37.bam,
```

| Column | Meaning |
| --- | --- |
| `sample` | BAM read-group `SM` value. All read groups in the BAM must agree. |
| `label` | Unique output label, defaulting to `sample`. Include depth, seed, or library type when several BAMs share the same sample name. |
| `bam` | Path to one BAM, absolute or relative to the CSV. |
| `sex` | Required for Sawfish CNVs. Use `1` or `M` for XY and `2` or `F` for XX. This column is optional for other runs. |
| `technology` | Optional per-row caller selection. Use `hifi` or `shortread`. Aliases `lr`, `lrhmw`, and `sr` also work. |
| `type` | Optional fallback when `technology` is blank. `lr` and `lrhmw` select HiFi callers and `sr` selects short-read callers. |

Rows without a technology or recognised type use `--technology`, which defaults to `hifi`.

All BAMs in a run must match the same uncompressed reference FASTA with an adjacent `.fai` file. Set your paths in [`conf/references.config`](../../conf/references.config) or pass them on the command line. Supply `-c custom.config` only when you need run-specific overrides.

## Run

Run both technologies from the example CSV with the shared reference settings.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --input samples.csv --outdir results/sv-call
```

Submit Nextflow as a Slurm job from the project directory containing the `util_pipelines/` checkout. [Slurm launch script](../../examples/sv-call.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-call.slurm.sh samples.csv results/sv-call
```

Set `UTIL_PIPELINES_DIR` for a checkout elsewhere or `NXF_WORK` to change the work directory. The first two script arguments set the input CSV and output directory. Add Nextflow options after them, such as `-c site.config` or `--merge false`. Use `sbatch --partition` to override the controller partition. Set `process.queue` in a site config to override the worker queue.

The default Sawfish run uses breakpoint and read-depth evidence in one callset. Configure `cnv_excluded_regions` and the appropriate `cnv_expected_xy_cn` or `cnv_expected_xx_cn` BED for the samples in the CSV. Put expected copy number in BED column 5. Use `--sawfish_cnv false` for breakpoint-only Sawfish calling. [Sawfish user guide](https://github.com/PacificBiosciences/sawfish/blob/main/docs/user_guide.md)

Both HiFi callers default to a 50 bp minimum SV size. Sniffles2 can use the optional `tandem_repeats` BED.

For a short-read CSV without technology columns, set `--technology shortread`. Use a separate run with the matching `--fasta` when short-read and HiFi BAMs use different references.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --technology shortread --input shortread.csv \
    --fasta /refs/GRCh38.fa --outdir results/shortread
```

To include GATK gCNV in a short-read run, use `--callers manta,tiddit,gatk`. For a mixed run, use `--callers sawfish,sniffles2,manta,tiddit,gatk`. Supply these paths on the command line or in the shared config.

| Parameter | Input |
| --- | --- |
| `gcnv_intervals` | Counting interval list covering all intervals used by the models |
| `gcnv_sequence_dictionary` | Sequence dictionary for the BAM reference |
| `gcnv_ploidy_model` | Extracted, trained GATK contig-ploidy model directory |
| `gcnv_model_shards` | Comma-separated paths to the extracted, trained GATK CNV model shards |

GATK uses the models in CASE mode. Use models compatible with the GATK version and reference, with `--gcnv_allosomal_contigs` matching the reference contig names (`chrX,chrY` by default).

Use `--callers` to select callers or change merge priority. Include at least one caller from each technology present in the CSV. Set `--merge false` to publish independent callsets only when running multiple callers. Pass their `callsets.csv` to [SV merging](../sv-merge/) at any time. Run `nextflow run pipelines/sv-call --help` for the other parameters. Add `-resume` to reuse completed tasks.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `callers/<label>/`, `callsets.csv` | Independent indexed VCFs and their CSV when running multiple callers |
| `vcf/<label>/`, `samplesheet.csv` | Indexed `merged.vcf.gz` if merging, or indexed `<caller>.vcf.gz` for a single caller |
| `callers/<label>/gatk/` | Native gCNV segments VCF and audit TSV when GATK is selected |

Both CSV outputs include a `technology` column with `hifi` or `shortread`.

The GATK caller VCF uses `GT=0/1` for called deletions and duplications so they can be merged with other callers. `OGT` and `CN` retain the original genotype and copy number.

# SV calling

Call singleton SVs from coordinate-sorted BAMs. Select one sequencing technology per run.

| `--technology` | BAM type | Default callers and merge priority | Additional callers |
| --- | --- | --- | --- |
| `hifi` (default) | PacBio HiFi | Sawfish 2.3.1, Sniffles2 2.8.0 | |
| `shortread` | Paired-end short reads | Manta 1.6.0, TIDDIT 3.9.7 | GATK gCNV 4.6.2.0 |

## Input

Copy the [example CSV](assets/samplesheet.csv). The pipeline indexes each BAM for you.

```csv
sample,label,bam,sex
HG002,HG002_15x_seed37_lr,reads/HG002.hifi.bam,1
```

| Column | Meaning |
| --- | --- |
| `sample` | BAM read-group `SM` value. All read groups in the BAM must agree. |
| `label` | Unique output label, defaulting to `sample`. Include depth, seed, or library type when several BAMs share the same sample name. |
| `bam` | Path to one BAM, absolute or relative to the CSV. |
| `sex` | Required for Sawfish CNVs. Use `1` or `M` for XY and `2` or `F` for XX. This column is optional for other runs. |

Use the uncompressed reference FASTA that matches the BAM, with an adjacent `.fai` file. Set your paths in [`conf/references.config`](../../conf/references.config) or pass them on the command line. Supply `-c custom.config` only when you need run-specific overrides.

## Run

The HiFi run loads your shared reference settings by default.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --input hifi.csv --outdir results/hifi
```

The default Sawfish run uses breakpoint and read-depth evidence in one callset. Configure `cnv_excluded_regions` and the appropriate `cnv_expected_xy_cn` or `cnv_expected_xx_cn` BED for the samples in the CSV. Put expected copy number in BED column 5. Use `--sawfish_cnv false` for breakpoint-only Sawfish calling. [Sawfish user guide](https://github.com/PacificBiosciences/sawfish/blob/main/docs/user_guide.md)

Both HiFi callers default to a 50 bp minimum SV size. Sniffles2 can use the optional `tandem_repeats` BED.

For short reads, set `--technology shortread`. This example supplies the reference on the command line.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --technology shortread --input shortread.csv \
    --fasta /refs/GRCh38.fa --outdir results/shortread
```

To include GATK gCNV, use `--callers manta,tiddit,gatk`. Supply these paths on the command line or in the shared config.

| Parameter | Input |
| --- | --- |
| `gcnv_intervals` | Counting interval list covering all intervals used by the models |
| `gcnv_sequence_dictionary` | Sequence dictionary for the BAM reference |
| `gcnv_ploidy_model` | Extracted, trained GATK contig-ploidy model directory |
| `gcnv_model_shards` | Comma-separated paths to the extracted, trained GATK CNV model shards |

GATK uses the models in CASE mode. Use models compatible with the GATK version and reference, with `--gcnv_allosomal_contigs` matching the reference contig names (`chrX,chrY` by default).

Use `--callers` to select one caller or change merge priority. Set `--merge false` to publish independent callsets only when running multiple callers. Pass their `callsets.csv` to [SV merging](../sv-merge/) at any time. Run `nextflow run pipelines/sv-call --help` for the other parameters. Add `-resume` to reuse completed tasks.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `callers/<label>/`, `callsets.csv` | Independent indexed VCFs and their CSV when running multiple callers |
| `vcf/<label>/`, `samplesheet.csv` | Indexed `merged.vcf.gz` if merging, or indexed `<caller>.vcf.gz` for a single caller |
| `callers/<label>/gatk/` | Native gCNV segments VCF and audit TSV when GATK is selected |

The GATK caller VCF uses `GT=0/1` for called deletions and duplications so they can be merged with other callers. `OGT` and `CN` retain the original genotype and copy number.

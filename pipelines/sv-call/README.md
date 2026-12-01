# SV calling

Call singleton SVs from coordinate-sorted PacBio HiFi BAMs with Sawfish 2.3.1 and Sniffles2 2.8.0. When both callers are selected, SVDB 2.12.0 merges within each caller and then across callers. The caller order determines merge priority.

## Input

Copy the [example CSV](assets/samplesheet.csv) and edit it for your run.

```csv
sample,bam
HG002,reads/HG002.hifi.bam
```

| Column | Meaning |
| --- | --- |
| `sample` | BAM read-group `SM` value. All read groups in the BAM must agree. |
| `bam` | One coordinate-sorted BAM per row. Paths are absolute or relative to the CSV. |
| `label` | Optional unique output label, defaulting to `sample`. Use distinct labels for multiple BAMs with the same `SM`. |
| `sex` | Optional. Use `1` or `M` for the XY expected-copy-number BED, `2` or `F` for XX, or `0` for unknown. |

Sample names and labels start with a letter or digit and may contain letters, digits, dots, underscores, and hyphens. Supply the matching uncompressed reference FASTA with its adjacent `.fai` file. The pipeline builds fresh BAM indexes.

## Run

Run from the repository root with your samplesheet and reference.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --input samples.csv --fasta refs/GRCh38.fa --outdir results/sv-call
```

Use `-profile docker` for local Docker. Sawfish tasks request 8 CPUs and 48 GB by default. Pass `-c site.config` to set site-specific resources or queues. Re-run the same launch command with `-resume` to reuse completed tasks.

- Use `--callers sniffles2` or `--callers sawfish` for one caller. The default priority is `sawfish,sniffles2`.
- Both callers use a minimum SV size of 50 bp. Sniffles2 defaults to 3 supporting reads and a minimum alignment length of 500 bp. Use `--tandem_repeats repeats.bed` to supply a repeat BED.
- Sawfish depth-based CNV calling is opt-in. Pass `--sawfish_cnv`, `--cnv_excluded_regions`, and the appropriate `--cnv_expected_xy_cn` and/or `--cnv_expected_xx_cn` BEDs. Fill in `sex` for each row and put expected copy number in BED column 5.

Run `nextflow run pipelines/sv-call --help` for all parameters.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `samplesheet.csv` | One row per callset with sample, label, published VCF path, and sex. |
| `vcf/<label>/` | Primary BGZF VCF and Tabix index. The file is `merged.vcf.gz` for two callers or `<caller>.vcf.gz` for one. |
| `callers/<label>/` | Individual indexed caller VCFs when running both callers. |

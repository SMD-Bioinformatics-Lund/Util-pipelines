# BAM downsampling

Make a reproducible panel from coordinate-sorted BAMs. Samtools samples by read template, so paired reads and alignments with the same read name stay together. Mosdepth measures source and achieved mean coverage over the reference sequences in the BAM.

## Input

Copy the [example CSV](assets/samplesheet.csv). Required columns are `sample,bam`. An optional unique `label` defaults to `sample`. Include `sex` if you plan to use the output CSV for Sawfish CNVs.

```csv
sample,bam,sex
HG002,reads/HG002.hifi.bam,1
```

`sample` should match the BAM read-group `SM` for downstream calling. BAM paths are absolute or relative to the CSV. The pipeline builds the BAM indexes it uses.

## Run

```bash
nextflow run pipelines/downsample -profile slurm,singularity \
    --input samples.csv --depths 15,20 --seeds 42,43 --outdir results/downsample
```

- `--depths` sets target mean coverage in x. Each target must be below the measured source depth. The achieved depth varies with the sampled reads.
- `--fractions 0.25,0.5` sets template sampling fractions. You can combine fractions and depths in one run.
- Each requested fraction or depth runs once per seed. The default seed is `42`.

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `bam/<label>/` | Downsampled BAM and index. Labels include the depth or fraction and seed. |
| `samplesheet.csv` | Downsampled BAMs ready for [SV calling](../sv-call/), with original sample names preserved. |
| `coverage.csv` | Source depth, requested sampling, fraction, seed, and measured achieved depth. |
| `coverage/` | Mosdepth summaries for source and downsampled BAMs. |

# SV merging

Merge independent caller VCFs for each sample label with SVDB 2.12.0. Use the `callsets.csv` produced by [SV calling](../sv-call/) or create a CSV based on the [example](assets/samplesheet.csv).

```csv
sample,label,caller,vcf
HG002,HG002_30x_lr,sawfish,calls/sawfish.vcf.gz
HG002,HG002_30x_lr,sniffles2,calls/sniffles2.vcf.gz
```

Give each label at least two distinct callers from the same sequencing technology. Use `sawfish` and `sniffles2` for HiFi or any combination of `manta`, `tiddit`, and `gatk` for short reads. All VCFs in a label must use the same reference and contain the same single `sample`. Paths can be absolute or relative to the CSV. An optional `sex` column is carried forward.

For GATK gCNV, use the indexed `gatk.vcf.gz` from SV calling. It represents the segments as biallelic deletions and duplications.

```bash
nextflow run pipelines/sv-merge -profile slurm,singularity \
    --input results/sv-call/callsets.csv --outdir results/sv-merge
```

The default priority is Sawfish, Sniffles2 for HiFi and Manta, TIDDIT, GATK for short reads. Supply `--priority` as a comma-separated list that includes every input caller to change the order. The standalone workflow uses the same merge settings as SV calling.

Each label gets `vcf/<label>/merged.vcf.gz` and its Tabix index. The output `samplesheet.csv` records the technology for each label and can feed [annotation](../sv-annotate/) or [GIAB benchmarking](../sv-benchmark/).

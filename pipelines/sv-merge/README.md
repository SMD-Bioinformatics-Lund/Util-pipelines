# SV merging

Merge independent caller VCFs for each sample label. Use the `callsets.csv` produced by [SV calling](../sv-call/) or create a CSV based on the [example](assets/samplesheet.csv).

```csv
sample,label,caller,vcf
HG002,HG002_30x_lr,sawfish,calls/sawfish.vcf.gz
HG002,HG002_30x_lr,sniffles2,calls/sniffles2.vcf.gz
```

Give each label at least two distinct callers from the same sequencing technology. Use `sawfish` and `sniffles2` for HiFi or any combination of `manta`, `tiddit`, and `gatk` for short reads. All VCFs in a label must use the same reference and contain the same single `sample`. Paths can be absolute or relative to the CSV. An optional `sex` column is carried forward.

With a `settings` column, each label is merged independently for each settings value. Labelled VCFs are written under `settings/<settings>/vcf/<label>/`, and the output CSV carries the settings name.

For GATK gCNV, use the indexed `gatk.vcf.gz` from SV calling. It represents the segments as biallelic deletions and duplications.

```bash
nextflow run pipelines/sv-merge -profile slurm,singularity \
    --input results/sv-call/callsets.csv --outdir results/sv-merge
```

The default `--method svdb` uses SVDB 2.12.2. The highest-priority caller in a cluster supplies the representative allele and its breakpoints. The default priority is Sawfish, Sniffles2 for HiFi and Manta, TIDDIT, GATK for short reads. Override it with `--priority` and a list covering all input callers. Each label gets `vcf/<label>/merged.vcf.gz` and its Tabix index. [SV calling merge rules](../sv-call/#merging)

## Compare with Truvari

Use `--method truvari` for Truvari 5.5.0 or `--method both` to produce both callsets from the same inputs. Truvari requires the matching FASTA and its adjacent `.fai`. It collapses biallelic DEL, INS, INV, and DUP calls of 50–50,000 bp with an alternate genotype and PASS or unfiltered status. Each match to the kept record requires 70% reciprocal overlap, 70% size similarity and, where sequence is available, 70% sequence similarity. Truvari models an insertion's interval using its size. Matching is across callers, keeps the leftmost representative, and leaves breakends as independent records. [Truvari collapse](https://github.com/ACEnglish/truvari/wiki/collapse)

Submit both methods from the project directory containing the `util_pipelines/` checkout. The first two arguments set the caller CSV and results directory. Pass extra Nextflow options after them, such as `--fasta refs/GRCh38.fa`. [Slurm launch script](../../examples/sv-merge.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-merge.slurm.sh \
    results/sv-call/callsets.csv results/sv-merge-comparison
```

```bash
nextflow run pipelines/sv-merge -profile slurm,singularity \
    --input results/sv-call/callsets.csv --method both \
    --fasta refs/GRCh38.fa --outdir results/merge-comparison

python3 bin/sv-benchmark-samplesheet.py \
    results/sv-call/callsets.csv results/merge-comparison/samplesheet.csv > benchmark.csv
```

In the comparison, `svdb.vcf.gz` and `truvari.vcf.gz` have distinct `caller` labels in `samplesheet.csv`. The Truvari output preserves the kept record's allele and genotype. The `collapsed.vcf` alongside it records the removed calls, with `TRUVARI_CALLER` and `TRUVARI_CLUSTER` linking them to their representative. Use `benchmark.csv` for the [GIAB benchmark](../sv-benchmark/).

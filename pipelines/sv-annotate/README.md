# SV annotation and ranking

Annotate GRCh38 SVs with Ensembl VEP 115.2 and AnnotSV 3.5.9, then run GENMOD 3.9 with the bundled Lund SV rank model v5.3.

## Input

Use the [example CSV](assets/samplesheet.csv) or the published `samplesheet.csv` from [SV calling](../sv-call/). Provide one coordinate-sorted, biallelic, single-sample VCF per row. `sample` must match its VCF header and `vcf` can be a plain or BGZF-compressed VCF. An optional unique `label` defaults to `sample`. Set `sex` to `1` or `M` for XY, `2` or `F` for XX, or `0` for unknown.

```csv
sample,vcf,sex
HG002,calls/HG002.vcf.gz,1
```

Supply a matching uncompressed GRCh38 FASTA with its adjacent `.fai`. Copy the [resource JSON](assets/resources.example.json). Paths inside the JSON are absolute or relative to the JSON file.

| Resource key | Required file or directory |
| --- | --- |
| `vep_cache` | Cache root containing `homo_sapiens_merged/115_GRCh38/`. |
| `vep_plugins` | Directory containing the release 115 LoFtool plugin and `LoFtool_scores.txt`. |
| `vep_synonyms` | VEP chromosome synonyms file for the reference. |
| `gnomad_sv` | GRCh38 gnomAD SV VCF in BGZF format with an adjacent `.tbi`. Use a source with INFO fields `AF`, `FREQ_HOMALT`, and `SVTYPE`. |
| `annotsv_db` | Prepared AnnotSV Human annotation root containing `Annotations_Human/`. |

For additional Lund scoring evidence, add any of these entries to the JSON.

| Optional keys | Resource |
| --- | --- |
| `omim_morbid` | OMIM morbid gene symbols, one per line. |
| `dbvar_del`, `dbvar_dup`, `dbvar_ins`, `dbvar_headers` | Supply all four together. Each type-specific BED has `chrom,start,end,dbvar,dbVar_status,CLNSIG,CLNASS,CLNACC` columns in that order, separated by tabs. The header file declares those INFO fields. |
| `artefact_vcf` | SVDB cohort export with `Obs` and `Frq` INFO fields for local frequency annotation. |

[VEP cache setup](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html) · [AnnotSV resource setup](https://bigest-icube.fr/AnnotSV/downloads)

## Run

```bash
nextflow run pipelines/sv-annotate -profile slurm,singularity \
    --input samples.csv --fasta refs/GRCh38.fa \
    --resources annotation.json --outdir results/sv-annotate
```

## Output

Ranks are computed for PASS and unfiltered SVs with VEP consequences. The ranked VCF retains the input alleles and genotypes, with `RankScore` and `RankResult` added to INFO.

| Path under `--outdir` | Contents |
| --- | --- |
| `samples/<label>/ranked.vcf.gz` | Coordinate-sorted annotated VCF and adjacent Tabix index. |
| `samples/<label>/ranked.tsv` | Variants in decreasing score order with component scores. |
| `samples/<label>/annotsv.tsv` | Native AnnotSV report. |
| `samples/<label>/breakends.vcf.gz` | Breakend records in a separate indexed VCF. |
| `samples/<label>/unannotated.vcf.gz` | Indexed VCF of eligible non-breakends without VEP consequences. |
| `samplesheet.csv` | Published ranked VCF paths for downstream analysis. |

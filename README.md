# Utility pipelines

Reusable Nextflow DSL2 pipelines with nf-core-style CSV samplesheets, versioned tool environments, and per-pipeline usage guides. [nf-core usage conventions](https://nf-co.re/docs/running/run-pipelines)

| Pipeline | Input | Output |
| --- | --- | --- |
| [Downsampling](pipelines/downsample/) | Coordinate-sorted BAMs | Downsampled BAMs, indexes, and measured coverage |
| [SV calling](pipelines/sv-call/) | Coordinate-sorted PacBio HiFi BAMs | Indexed singleton SV VCFs from Sawfish and Sniffles2 |
| [SV annotation and ranking](pipelines/sv-annotate/) | GRCh38 SV VCFs and annotation resources | GENMOD scores, ranked TSVs, and optional population evidence |
| [GIAB SV benchmarking](pipelines/sv-benchmark/) | SV VCFs, GIAB truth, and confident regions | Truvari metrics and an optional depth-versus-F1 report |

Use Nextflow 25.10 or later. Run from a clone of this repository and select the pipeline directory. Choose `-profile docker`, `-profile singularity`, `-profile apptainer`, or `-profile conda` for tool dependencies. Add `slurm` to the profile list for cluster execution.

```bash
nextflow run pipelines/sv-call --help
```

Paths in an input CSV can be absolute or relative to that CSV. Downsampling publishes a `samplesheet.csv` for SV calling. The VCF samplesheets from SV calling and annotation can go directly into benchmarking.

# Utility pipelines

Reusable Nextflow DSL2 pipelines with nf-core-style CSV samplesheets, versioned tool environments, and per-pipeline usage guides. [nf-core usage conventions](https://nf-co.re/docs/running/run-pipelines)

| Pipeline | Input | Output |
| --- | --- | --- |
| [SV calling](pipelines/sv-call/) | Coordinate-sorted PacBio HiFi BAMs | Indexed singleton SV VCFs from Sawfish and Sniffles2 |

Use Nextflow 25.10 or later. Run from a clone of this repository and select the pipeline directory. Choose `-profile docker`, `-profile singularity`, `-profile apptainer`, or `-profile conda` for tool dependencies. Add `slurm` to the profile list for cluster execution.

```bash
nextflow run pipelines/sv-call --help
```

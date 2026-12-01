# Utility pipelines

Reusable Nextflow DSL2 pipelines with nf-core-style CSV samplesheets, versioned tool environments, and per-pipeline usage guides. [nf-core usage conventions](https://nf-co.re/docs/running/run-pipelines)

| Pipeline | Input | Output |
| --- | --- | --- |
| [Downsampling](pipelines/downsample/) | Coordinate-sorted BAMs | Downsampled BAMs, indexes, and measured coverage |
| [SV calling](pipelines/sv-call/) | Coordinate-sorted HiFi or paired-end short-read BAMs | Indexed caller VCFs and optional merged VCFs |
| [SV merging](pipelines/sv-merge/) | Singleton caller VCFs | One indexed merged VCF per sample label |
| [SV annotation and ranking](pipelines/sv-annotate/) | GRCh38 SV VCFs and annotation resources | GENMOD scores, ranked TSVs, and optional population evidence |
| [GIAB SV benchmarking](pipelines/sv-benchmark/) | SV VCFs, GIAB truth, and confident regions | Truvari metrics and an optional depth-versus-F1 report |

Use Nextflow 25.10 or later. Run from a clone of this repository and select the pipeline directory. Choose `-profile docker`, `-profile singularity`, `-profile apptainer`, or `-profile conda` for tool dependencies. Add `slurm` to the profile list for cluster execution.

```bash
nextflow run pipelines/sv-call --help
```

Paths in an input CSV can be absolute or relative to that CSV. Downsampling publishes a `samplesheet.csv` for SV calling. SV calling publishes a `callsets.csv` for standalone merging when multiple callers run. Primary VCF samplesheets from calling, merging, and annotation can go directly into benchmarking.

The `slurm` profile defaults worker jobs to `grace-lowest`. The Slurm launch scripts submit the Nextflow controller to `grace-low`. [SV calling template](examples/sv-call.slurm.sh) · [GIAB benchmarking template](examples/sv-benchmark.slurm.sh)

## Shared references

Set standard reference paths once in [`conf/references.config`](conf/references.config). Each pipeline loads the settings it supports. Use absolute paths accessible from the compute nodes and fill in the resources your workflows use.

Pass `-c custom.config` when you need overrides. For example, put `params.fasta = '/refs/alternate.fa'` in that file. Nextflow parameters passed on the command line take precedence over config values. The launch summary lists parameters that differ from the built-in defaults.

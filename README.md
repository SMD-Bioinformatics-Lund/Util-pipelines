# Utility pipelines

Reusable Nextflow DSL2 pipelines with nf-core-style CSV samplesheets, versioned tool environments, and per-pipeline usage guides. [nf-core usage conventions](https://nf-co.re/docs/running/run-pipelines)

| Pipeline | Input | Output |
| --- | --- | --- |
| [Downsampling](pipelines/downsample/) | Coordinate-sorted BAMs | Downsampled BAMs, indexes, and measured coverage |
| [SV calling](pipelines/sv-call/) | Coordinate-sorted HiFi or paired-end short-read BAMs | Indexed caller VCFs and optional merged VCFs |
| [SV merging](pipelines/sv-merge/) | Singleton caller VCFs | Indexed SVDB and/or Truvari merged VCFs |
| [SV annotation and ranking](pipelines/sv-annotate/) | GRCh38 SV VCFs and annotation resources | GENMOD scores, ranked TSVs, and optional population evidence |
| [GIAB SV benchmarking](pipelines/sv-benchmark/) | SV VCFs, GIAB truth, and confident regions | Truvari metrics, plots, and optional GIAB genomic stratification |
| [SV benchmarking by depth](pipelines/sv-benchmark/depth/) | Source BAMs with target depths or a CSV of downsampled BAMs | Individual and merged callsets, Truvari metrics by coverage and type, optional length and BED strata |

Use Nextflow 25.10 or later. Run from a clone of this repository and select the pipeline directory. Choose `-profile docker`, `-profile singularity`, `-profile apptainer`, or `-profile conda` for tool dependencies. Add `slurm` to the profile list for cluster execution.

```bash
nextflow run pipelines/sv-call --help
```

Paths in an input CSV can be absolute or relative to that CSV. Downsampling publishes a `samplesheet.csv` for SV calling. SV calling publishes a `callsets.csv` for standalone merging when multiple callers run. Primary VCF samplesheets from calling, merging, and annotation can go directly into benchmarking.

To run those steps in one command, use the [depth benchmark launcher](examples/sv-depth.slurm.sh). Its [guide and workflow diagram](pipelines/sv-benchmark/depth/README.md) cover caller selection, the Hopper OLWGS GATK models, merge settings, software versions and stratified reports.

The `slurm` profile defaults worker jobs to `grace-lowest`. The Slurm launch scripts submit the Nextflow controller to `grace-low`. [SV calling template](examples/sv-call.slurm.sh) · [SV merging template](examples/sv-merge.slurm.sh) · [SV annotation template](examples/sv-annotate.slurm.sh) · [GIAB benchmarking template](examples/sv-benchmark.slurm.sh)

Run paired Lund/Stockholm rank evaluation on Hopper for clinical targets or the public HG002 benchmark. [Clinical target evaluation](pipelines/sv-annotate/clinical-evaluation.md) · [HG002 rank workflow](pipelines/sv-benchmark/README.md#compare-rank-scores)

## Shared references

Set standard reference paths once in [`conf/references.config`](conf/references.config). Each pipeline loads the settings it supports. Use absolute paths accessible from the compute nodes and fill in the resources your workflows use.

Pass `-c custom.config` when you need overrides. For example, put `params.fasta = '/refs/alternate.fa'` in that file. Nextflow parameters passed on the command line take precedence over config values. The launch summary lists parameters that differ from the built-in defaults.

## Run settings and trace

After parameter validation, each run saves the effective pipeline parameters, profile, config file paths, and Nextflow run details under `pipeline_info/run-settings-*.json` in the output directory. [nf-core output convention](https://nf-co.re/docs/running/run-pipelines#testing-with-test-data)

Nextflow saves a task trace under `pipeline_info/trace-*.tsv` in `--outdir`, with job IDs, status, timing, and resource usage. Resuming adds a new settings record and trace. Pass `-with-trace /path/to/trace.tsv` to choose a different trace location. [Nextflow trace documentation](https://docs.seqera.io/nextflow/reports#trace-file)

## Task temporary files

Each task uses its Nextflow work directory for `TMPDIR`. To use another location, set `env.TMPDIR` in a site config to a writable directory available on every worker and visible inside its container. [Shared config](conf/base.config)

## Singularity image cache

The `singularity` profile uses automatic mounts and defaults to `/fs2/jakob/containers` for Nextflow images. Set `NXF_SINGULARITY_CACHEDIR` or specify `singularity.cacheDir` in a site config to use another directory shared by the launch host and compute nodes. [Shared config](conf/base.config) · [Nextflow Singularity settings](https://docs.seqera.io/nextflow/container/singularity)

Check all module images from this checkout, then stage missing ones on a host with internet access. The check returns status 1 when images are missing.

```bash
python3 util_pipelines/bin/singularity-cache.py --cache-dir /fs2/jakob/containers
python3 util_pipelines/bin/singularity-cache.py --cache-dir /fs2/jakob/containers \
    --pull-dir /scratch/singularity-stage
```

The pull step uses `singularity` from your environment and writes complete images to the staging directory. Copy those files into the cache where it is writable, keeping their filenames. Repeating the pull skips files already in the cache or staging directory.

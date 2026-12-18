# SV calling

Call singleton SVs from coordinate-sorted PacBio HiFi and paired-end short-read BAMs.

| Technology | BAM type | Default callers and merge priority | Additional callers |
| --- | --- | --- | --- |
| `hifi` (default) | PacBio HiFi | Sawfish 2.3.1, Sniffles2 2.8.0 | |
| `shortread` | Paired-end short reads | Manta 1.6.0, TIDDIT 3.9.7, plus GATK gCNV 4.1.9.0 with an OLWGS platform | GATK gCNV 4.6.2.0 with compatible custom models |

## Input

Copy the [example CSV](assets/samplesheet.csv). The pipeline indexes each BAM for you.

```csv
sample,label,type,bam,sex
HG002,HG002_15x_seed37_lr,lr,reads/lr/HG002_15x_seed37.bam,1
HG002,HG002_15x_seed37_sr,sr,reads/sr/HG002_15x_seed37.bam,
```

| Column | Meaning |
| --- | --- |
| `sample` | BAM read-group `SM` value. All read groups in the BAM must agree. |
| `label` | Unique output label, defaulting to `sample`. Include depth, seed, or library type when several BAMs share the same sample name. |
| `bam` | Path to one BAM, absolute or relative to the CSV. |
| `sex` | Required for Sawfish CNVs and OLWGS model selection. Use `1` or `M` for XY and `2` or `F` for XX. |
| `platform` | Optional OLWGS platform for short reads. Use `illumina` for NovaSeq 6000 or `illuminax` for NovaSeq X. |
| `technology` | Optional per-row caller selection. Use `hifi` or `shortread`. Aliases `lr`, `lrhmw`, and `sr` also work. |
| `type` | Optional fallback when `technology` is blank. `lr` and `lrhmw` select HiFi callers and `sr` selects short-read callers. |

Rows without a technology or recognised type use `--technology`, which defaults to `hifi`.

All BAMs in a run must match the same uncompressed reference FASTA with an adjacent `.fai` file. Set your paths in [`conf/references.config`](../../conf/references.config) or pass them on the command line. Supply `-c custom.config` only when you need run-specific overrides.

## Run

Run both technologies from the example CSV with the shared reference settings.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --input samples.csv --outdir results/sv-call
```

Submit Nextflow as a Slurm job from the project directory containing the `util_pipelines/` checkout. [Slurm launch script](../../examples/sv-call.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-call.slurm.sh samples.csv results/sv-call
```

Set `UTIL_PIPELINES_DIR` for a checkout elsewhere or `NXF_WORK` to change the work directory. The first two script arguments set the input CSV and output directory. Add Nextflow options after them, such as `-c site.config` or `--merge false`. Use `sbatch --partition` to override the controller partition. Set `process.queue` in a site config to override the worker queue.

Slurm runs allow two worker jobs per run by default, counting both queued and running jobs. Set `UTIL_PIPELINES_MAX_JOBS` in the launch script or before `sbatch` to change the limit. [Nextflow executor settings](https://docs.seqera.io/nextflow/executor#configuring-executors)

For a short-read CSV without technology columns, set `--technology shortread`. Use a separate run with the matching `--fasta` when short-read and HiFi BAMs use different references.

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --technology shortread --input shortread.csv \
    --fasta /refs/GRCh38.fa --outdir results/shortread
```

Run `nextflow run pipelines/sv-call --help` for the other parameters. Add `-resume` to reuse completed tasks.

## Caller settings

| Caller | CPUs | Memory | Time | Defaults and key choices |
| --- | ---: | ---: | --- | --- |
| Sawfish | 4 | 40 GB | 24 h per stage | Runs `discover` followed by single-sample `joint-call`. Uses 50 bp minimum indel size and MAPQ 5 for SV evidence. Calls read-depth CNVs by default. |
| Sniffles2 | 4 | 40 GB | 12 h | Uses 50 bp minimum SV length, 3 supporting reads, 500 bp minimum alignment length, and MAPQ 20. Uses the `tandem_repeats` BED when configured. |
| Manta | 56 | 150 GB | 15 h | Runs single-sample diploid germline WGS calling with 50 bp minimum scored size, 3 minimum candidate spanning observations, and 20 minimum passing variant QUAL. |
| TIDDIT | 2 | 15 GB | 10 h | Uses 50 bp minimum SV size, MAPQ 5, support thresholds of 3 pairs and 3 split reads, and local assembly. Baseline ploidy is 2. |
| GATK gCNV | 10 | 50 GB | 7 h + 3 h per model shard | Optional short-read caller. Counts reads in model intervals, infers contig ploidy, calls in CASE mode, and emits segments. The extra `QS` threshold `--gcnv_min_quality` defaults to 0. |

Sawfish CNV calling uses `cnv_excluded_regions` and the appropriate `cnv_expected_xy_cn` or `cnv_expected_xx_cn` BED for the samples in the CSV. Put expected copy number in BED column 5. Use `--sawfish_cnv false` for breakpoint-only Sawfish calling. [Sawfish user guide](https://github.com/PacificBiosciences/sawfish/blob/main/docs/user_guide.md)

Short-read requests follow the OLWGS whole-genome caller settings. GATK runs the stages sequentially in one task with the peak CPU and memory requests and the sum of the stage times. Its Java heap is capped at 20 GiB for read counting and ploidy and 25 GiB for calling and postprocessing.

Manta passes the task CPU and memory requests to its workflow as `-j` and `-g`. Override the process selectors in a site config when needed. [Caller resource defaults](nextflow.config)

### Reuse caller settings

Each run saves `pipeline_info/caller-settings-*.json` with the selected callers and their configurable settings. Copy and edit this file, then pass it to Nextflow with `-params-file`. Set individual values on the command line for a one-off override. `min_sv_size` applies to Sawfish and Sniffles2. Manta and TIDDIT have their own size settings. [Parameter reference](nextflow_schema.json)

To compare two configurations, use the same input CSV and write to separate output directories. Give each run a `--settings_label` so its VCFs keep that name in the published CSVs and [benchmark plots](../sv-benchmark/#compare-caller-settings).

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    -params-file baseline.json --settings_label baseline --input samples.csv --outdir results/baseline

nextflow run pipelines/sv-call -profile slurm,singularity \
    -params-file tuned.json --settings_label tuned --input samples.csv --outdir results/tuned
```

### TIDDIT assembly and reference index

By default, the pipeline builds one BWA index for TIDDIT. To save it for future runs, copy the five files from a completed `TIDDIT_REFERENCE` task to a shared reference location, keeping their names.

```bash
mkdir -p /refs/GRCh38/tiddit-bwa
cp /path/to/finished/task/reference.fa.{amb,ann,bwt,pac,sa} /refs/GRCh38/tiddit-bwa/
```

Use `--tiddit_bwa_index_dir /refs/GRCh38/tiddit-bwa` to reuse the index. Set `tiddit_bwa_index_dir` in the [shared reference config](../../conf/references.config) for repeated use. The five index files must come from the exact FASTA used for the run. The pipeline stages them as `reference.fa.amb`, `reference.fa.ann`, `reference.fa.bwt`, `reference.fa.pac`, and `reference.fa.sa`.

Set `--tiddit_assembly false` to run with TIDDIT's `--skip_assembly` option and skip BWA indexing. Use distinct output directories to compare both modes on the same input. [TIDDIT options](https://github.com/SciLifeLab/TIDDIT/tree/TIDDIT-3.9.7#the-sv-module)

### GATK resources

#### OLWGS models on Hopper

Supply `--sr_platform illumina` for NovaSeq 6000 or `--sr_platform illuminax` for NovaSeq X. Alternatively, fill in `platform` on each short-read CSV row. This adds GATK to the default short-read callers. An explicit `--callers` list takes precedence. Use one platform and sex per short-read panel and supply `sex` in the CSV. For example, with a NovaSeq X panel run

```bash
nextflow run pipelines/sv-call -profile slurm,singularity \
    --input shortread.csv --technology shortread --sr_platform illuminax \
    --outdir results/sv-call
```

The [model resolver](../../bin/olwgs_gcnv.py) uses `python3` on the launch host or the executable specified by `UTIL_PIPELINES_PYTHON`. The depth benchmark sets this automatically. For a standalone run on Hopper without Python on the path, load `GCCcore/12.3.0` and `Python/3.11.3` before submitting.

The resolver selects the matching WGS table row and its model shards before submitting tasks. The [OLWGS reference table and image](../sv-benchmark/depth/README.md#short-reads-with-olwgs-models) can be overridden with `--olwgs_ref_csv`, `--olwgs_dict` and `--olwgs_image`. The image is a local Singularity file shared with the workers. Each run records the selected resources in `pipeline_info/olwgs-*.json`.

The original segments retain the model chromosome names. The caller VCF uses the BAM reference names for merging. The conversion supports equal-length GRCh38 aliases such as `1` and `chr1` without changing coordinates. Reference masking and alignment differences can still affect counts.

#### Custom models

For GATK 4.6.2.0, omit the OLWGS options and CSV platform. Use `--callers manta,tiddit,gatk` for short reads or `--callers sawfish,sniffles2,manta,tiddit,gatk` for a mixed run. Supply these paths on the command line or in the shared config.

| Parameter | Input |
| --- | --- |
| `gcnv_intervals` | Counting interval list covering all intervals used by the models |
| `gcnv_sequence_dictionary` | Sequence dictionary for the BAM reference |
| `gcnv_ploidy_model` | Extracted, trained GATK contig-ploidy model directory |
| `gcnv_model_shards` | Comma-separated paths to the extracted, trained GATK CNV model shards |

Use models compatible with the GATK version and reference, with `--gcnv_allosomal_contigs` matching the reference contig names (`chrX,chrY` by default).

## Merging

`--merge true` is the default. Each label with multiple callers gets a merged VCF as well as the individual VCFs. SVDB 2.12.2 uses the order in `--callers` to choose which caller supplies the representative allele and breakpoints. Include at least one caller from each technology present in the CSV.

- **HiFi** uses a first pass per caller at 50% overlap and a 1 kb breakend distance. That pass uses `--no_intra` for Sawfish. The second pass merges across callers with SVDB defaults. Tags such as `sawfish_within_POS` preserve first-pass provenance alongside the second-pass caller tags.
- **Short reads** use one SVDB pass with `--no_intra`, `--pass_only`, 70% overlap, and a 2.5 kb breakend distance. The pipeline sets `--ins_distance`, `--ins_svlen_ratio`, and `--ins_seq_similarity` to 0. A merged deletion can use a symbolic TIDDIT allele. The benchmark resolves it against the reference.

Set `--merge false` for independent callsets when running multiple callers. Use `callsets.csv` to merge them later or compare SVDB and Truvari. [Standalone SV merging](../sv-merge/)

## Output

| Path under `--outdir` | Contents |
| --- | --- |
| `callers/<label>/`, `callsets.csv` | Independent indexed VCFs and their CSV when running multiple callers |
| `vcf/<label>/`, `samplesheet.csv` | Indexed `merged.vcf.gz` if merging, or indexed `<caller>.vcf.gz` for a single caller |
| `callers/<label>/gatk/` | Native gCNV segments VCF and audit TSV when GATK is selected |

Both CSV outputs include a `technology` column with `hifi` or `shortread`.

The GATK caller VCF uses `GT=0/1` for called deletions and duplications so they can be merged with other callers. `OGT` and `CN` retain the original genotype and copy number.

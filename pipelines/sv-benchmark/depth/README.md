# SV benchmarking across coverage levels

Run one command per donor from the project directory containing the `util_pipelines/` checkout. From inside the checkout, drop the `util_pipelines/` prefix from the commands below. The defaults compare **each caller and its SVDB merge** against HG002 GIAB v5.0q on GRCh38. Each depth gets separate **ALL, DEL and INS** rows with counts, precision, recall and F1.

**Before the first submission**, run `mkdir -p slurm_logs` in the directory where you run `sbatch`. Slurm opens the log before the launcher starts. The default is `slurm_logs/sv-depth-<jobid>.log` for both standard output and errors. To use a different existing directory, put `--output='other_logs/%x-%j.log'` immediately after `sbatch`. The placeholders expand to the job name and job ID.

## Start with an existing BAM samplesheet

Pass the same CSV used for [sv-call](../../sv-call/assets/samplesheet.csv). This example selects the standard HiFi rows at 20×, 25× and 30× and benchmarks the SVDB merges. Replace `downsampled.csv` with your file.

```bash
sbatch util_pipelines/examples/sv-depth.slurm.sh \
  --samplesheet downsampled.csv --types lr --depths 20,25,30 \
  --merged-only --outdir results/hifi-svdb
```

Omit `--types`, `--depths` and `--merged-only` to run all libraries, depths and individual callers in the sheet alongside their merges. For short reads, select the [OLWGS platform](#short-reads-with-olwgs-models) in the command or CSV. `--input` is an alias for `--samplesheet`. To preview the selections, run `bash` in place of `sbatch` and append `--dry-run`.

```csv
sample,label,type,bam,sex
HG002,HG002_20x_seed37_lr,lr,reads/lr/20x.bam,1
HG002,HG002_25x_seed37_lr,lr,reads/lr/25x.bam,1
HG002,HG002_30x_seed37_lr,lr,reads/lr/30x.bam,1
HG002,HG002_20x_seed37_lrhmw,lrhmw,reads/hmw/20x.bam,1
HG002,HG002_20x_seed37_sr,sr,reads/sr/20x.bam,
HG002,HG002_25x_seed37_sr,sr,reads/sr/25x.bam,
HG002,HG002_30x_seed37_sr,sr,reads/sr/30x.bam,
```

* Each row needs `sample` (the BAM read-group `SM`), a unique `label` and `bam`. Relative BAM paths resolve beside the CSV. `sex` takes `1`/`M` or `2`/`F` and defaults to `--sex` when blank. The wrapper writes the selected rows under the output directory and leaves the input sheet untouched.
* `--types lr,sr` selects standard HiFi and short reads. `lrhmw` selects HiFi HMW, which uses the LR callers and keeps its own library name. The reader accepts `type`, `technology`, or the library in the label. For a sheet with no library information, specify one type using `--types lr` or `--types sr`.
* Labels like `HG002_20x_seed37_lr` and `lr_depth-20_seed-37` supply depth and seed. Explicit `depth_x` and `seed` columns also work. Use `--seed 37` to select one seed. Without a seed filter all matching rows are retained. The wrapper never resamples CSV inputs.
* For a [downsample](../../downsample/README.md) output `samplesheet.csv`, the wrapper automatically joins a sibling `coverage.csv` by label. Use `--coverage-csv PATH` for a separate file. This retains requested and achieved depth and seed. Conflicting measurements or duplicate labels stop the run before submission to Nextflow.

## Short reads with OLWGS models

**Short reads default to Manta, TIDDIT and GATK gCNV.** On Hopper, set `--sr-platform illumina` for NovaSeq 6000 or `--sr-platform illuminax` for NovaSeq X. The following example assumes NovaSeq X. Choose the platform that generated the BAMs. The wrapper does not infer a sequencer from the filenames.

```bash
sbatch util_pipelines/examples/sv-depth.slurm.sh \
  --samplesheet downsampled.csv --types sr --depths 20,25,30 \
  --sr-platform illuminax --outdir results/sr-olwgs
```

Alternatively, add a `platform` column to the original CSV and omit `--sr-platform`. Use one platform and sex per short-read panel. These are example values for HG002.

```csv
sample,label,type,bam,sex,platform
HG002,HG002_20x_seed37_sr,sr,reads/sr/20x.bam,1,illuminax
HG002,HG002_25x_seed37_sr,sr,reads/sr/25x.bam,1,illuminax
HG002,HG002_30x_seed37_sr,sr,reads/sr/30x.bam,1,illuminax
```

The [resolver](../../../bin/olwgs_gcnv.py) follows the WGS profile in `olwgs/configs/nextflow.hopper.config` and the lookup in `olwgs/workflows/prepare_input_and_meta_channels.nf` at revision `b2fd56b`. The checkout uses the shared Hopper resources directly. The OLWGS source repository is optional.

| Resource | OLWGS selection |
|---|---|
| WGS reference table | `/fs1/resources/ref/hg38/gatk_cnv/cnvref/wgs_gatk_ref_meta.csv` |
| Counting intervals and ploidy model | `intervals` and `ploidy_model` from the unique matching `platform,sex` row. `1` maps to `M` and `2` to `F` |
| CNV models | The row's `ref_folders` points to an `i,refpart` CSV. Each `refpart` supplies an extracted model directory. The `pon` column belongs to a separate coverage analysis |
| Model dictionary | `/fs1/resources/ref/hg38/fasta/GCA_000001405.15_GRCh38_no_alt_analysis_set_nochr.dict` |
| GATK image | `/fs1/resources/containers/gatk_4.1.9.0.sif` |

Use `--olwgs-ref-csv`, `--olwgs-dict` and `--olwgs-image` to override these paths. Relative paths in either reference CSV resolve beside that file. A dry run on Hopper checks the selected metadata row, model directories, interval lists, dictionary and image. If the default Hopper table is unavailable off cluster, the preview reports that the lookup is pending. A real run checks the files before starting any workflow and records the selected paths in `olwgs.json`.

The [GATK module](../../../modules/local/gatk_gcnv/main.nf) uses GATK 4.1.9.0 for `CollectReadCounts`, `DetermineGermlineContigPloidy`, `GermlineCNVCaller` in CASE mode per shard and `PostprocessGermlineCNVCalls`. The benchmark BAM and FASTA retain their own GRCh38 contig names. The [conversion code](../../../modules/local/gatk_gcnv/bin/olwgs_case.py) translates interval names for counting, returns count names to the model dictionary for inference, then translates the projected VCF back before merging. It requires unambiguous equal-length contigs and preserves coordinates. This handles names such as `1` and `chr1` on the same assembly. It performs no liftover or realignment. Masking and alignment differences from the OLWGS reference can still affect read counts.

All selected short-read callers run in [sv-call](../../sv-call/README.md#gatk-resources) and share the BAM index. With multiple callers, `sr/calls/callsets.csv` lists the VCFs used for merging and `sr/calls/callers/<label>/gatk.vcf.gz` contains the projected GATK calls. For GATK alone, see `sr/calls/samplesheet.csv` and `sr/calls/vcf/<label>/gatk.vcf.gz`. The original segments and the conversion audit are always under `sr/calls/callers/<label>/gatk/` when GATK runs.

To use the native `util_pipelines` GATK 4.6.2.0 workflow, omit the OLWGS platform and supply `--call-config configs/gcnv.config` with compatible models, following [gcnv.example.config](gcnv.example.config). To run Manta and TIDDIT alone, omit the OLWGS flags and set `--sr-callers manta,tiddit`.

## Start with downsampled BAM paths

For the 20×, 25× and 30× HiFi SVDB comparison, substitute your BAM pattern and read-group `SM`. The quoted `{depth}` is replaced once per target. This skips downsampling.

```bash
sbatch util_pipelines/examples/sv-depth.slurm.sh \
  --lr-ready 'reads/HG002_{depth}x.bam' --lr-sample HG002 \
  --depths 20,25,30 --merged-only --outdir results/hifi-paths
```

Both HiFi examples give **nine rows** in `<outdir>/metrics.tsv` for one BAM per depth. Omit `--merged-only` to include Sawfish and Sniffles2 individually, giving 27 rows. For unrelated filenames, replace the pattern with `--lr-ready 20=reads/a.bam --lr-ready 25=reads/b.bam --lr-ready 30=reads/c.bam`. A single depth accepts a literal BAM path.

## Start with a source BAM per technology

```bash
sbatch util_pipelines/examples/sv-depth.slurm.sh \
  --lr-bam reads/HG002.hifi.bam --sr-bam reads/HG002.sr.bam \
  --depths 20,25,30 --seed 37 \
  --lr-callers sawfish,sniffles2 --lr-merge both \
  --sr-merge svdb --sr-platform illuminax \
  --by-length --gene-bed genes=refs/genes.bed.gz --gene-bed exons=refs/exons.bed \
  --outdir results/hg002-depth
```

Keep either technology or both. Remove the SR options for a HiFi-only run. Set `--sr-platform` to the actual sequencer if including short reads. You can mix `--lr-ready` with `--sr-bam` and vice versa. A source BAM must have measured mean coverage **above the highest target**. Each target is sampled directly from the source with the same seed. The resulting panels share reads.

`--dry-run` reads any supplied CSVs and prints the plan without opening BAMs, creating directories or submitting jobs. Run `bash util_pipelines/examples/sv-depth.slurm.sh --help` for all options.

## Execution order and versions

The driver runs the selected HiFi stages, then the short-read stages, then one benchmark workflow for all requested callsets. Nextflow can run independent tasks within each stage in parallel.

![The four stages and software versions, from optional downsampling through separate HiFi and short-read callers, individual and merged callsets, and Truvari benchmarking](workflow.svg)

[Open the workflow diagram at full size](workflow.svg) · [Downsampling](../../downsample/main.nf) · [Calling](../../sv-call/main.nf) · [Merging](../../sv-merge/main.nf) · [Benchmarking](../main.nf)

The [Slurm driver](run.sh) loads Java 17.0.6, Singularity 3.8.0 and Nextflow 25.10.0. It checks `python3` and `python` for Python 3.8 or later on the launch host. If neither works, the batch job loads `GCCcore/12.3.0` and `Python/3.11.3`, with the site's default `Python` module as a fallback. To choose a specific executable, set `export UTIL_PIPELINES_PYTHON=/absolute/path/to/python` before submitting. The driver and the OLWGS model lookup use that same interpreter.

The workflows use nf-schema 2.7.0. The Manta image includes Python 2.7.15. The native GATK 4.6.2.0 image uses gcnvkernel 0.9. The OLWGS route uses the dedicated Hopper image above. TIDDIT uses local assembly and the configured BWA index by default. If index construction is enabled, `bwa index` runs inside the TIDDIT image without a separate version pin. The query ID script runs in the pysam 0.24.1 image with Python 3.12.

**Check the actual run** in `tools.tsv`. Each row gives the stage, Nextflow version, process and container reference from the trace. `commands.log` records the Nextflow invocations. `run.json` records the wrapper arguments, Python version and pipeline Git revision when available. For per-task timing, run settings and effective parameters, open each stage's `pipeline_info/` directory.

## Caller and merge choices

| Option | Default | Choices |
|---|---|---|
| `--lr-callers` | `sawfish,sniffles2` | Either HiFi caller or both |
| `--sr-callers` | `manta,tiddit,gatk` | Any ordered subset of these three callers |
| `--lr-merge` and `--sr-merge` | `svdb` for multiple callers, `none` for one | `none`, `svdb`, `truvari`, `both` |
| `--merged-only` | Off | Benchmark only the merged VCFs. Every selected technology needs a merge |

Merges are independent for each technology and depth. `both` runs SVDB and Truvari collapse on the same individual VCFs. Caller order sets **SVDB priority**. To prefer Sniffles2, use `--lr-callers sniffles2,sawfish`. Truvari collapse keeps the first representative by genomic order.

* **HiFi SVDB** first merges within each caller at 50% overlap and 1 kb breakend distance, with `--no_intra` for Sawfish. A second pass merges across callers with SVDB defaults.
* **Short-read SVDB** runs one pass with `--no_intra --pass_only`, 70% overlap, 2.5 kb breakend distance and all three insertion thresholds set to zero.
* **Truvari collapse** uses 70% overlap, size and sequence similarity where applicable. This step selects representatives. All callsets still go through the same Truvari benchmark.

To repeat a comparison using **SVDB 2.12.0**, add `--merge-config util_pipelines/pipelines/sv-benchmark/depth/svdb-2.12.0.config` to select [that image](svdb-2.12.0.config). The checkout defaults to 2.12.2. Matching the image alone does not reproduce older inputs or caller settings.

## What is measured

The benchmark accepts biallelic **50–50,000 bp** deletions and sequence-resolved insertions with an alternate genotype, PASS or unfiltered status and a reference span contained in confident regions. The pipeline resolves valid symbolic `<DEL>` alleles against the reference. **DUP is unassessed.** GATK gCNV reports DEL and DUP, so only its deletions contribute eligible calls. Its standalone INS result cannot measure an insertion caller. `ALL` combines eligible DEL and INS at one depth for one callset. It never pools coverage levels. The [benchmark code](../../../modules/local/truvari_bench/bin/benchmark.py) uses a 2 kb reference distance, 70% size and sequence similarity, allele-count matching and no refinement here.

| Table at the output root | Granularity |
|---|---|
| `metrics.tsv` | Technology × target depth × callset × `ALL`, `DEL` or `INS` |
| `length_groups.tsv` with `--by-length` | The same rows for 50–299, 300–399, 400–999, 1,000–4,999 and 5,000–50,000 bp |
| `regions.tsv` with `--gene-bed NAME=PATH` | Inside and outside each named track for every type, with `length_bp=ALL` and any requested length bins |

`--length-bins 50,100,500,1000` enables custom bins starting at those inclusive lower bounds. The last bin ends at 50,000. Each `--gene-bed` takes a plain or gzipped BED in the same assembly and contig naming as the truth set. The first three fields are chromosome, zero-based start and exclusive end. The track is the union of all intervals, so overlapping exons count once. Each name represents a set of regions. BED column four is ignored. Track results can overlap across files.

The reporter reuses the four **bench** decision VCFs and checks their counts against `summary.json`. Insertions use the one-base VCF anchor. Deletions use the REF span including the anchor. Any overlap counts as inside. Truth decisions use truth coordinates and lengths, query decisions use query coordinates and lengths. A matched pair can therefore straddle a region or length boundary.

* `precision = TP-comp / (TP-comp + FP)` and `recall = TP-base / (TP-base + FN)`. F1 is their harmonic mean. Blank ratios have a zero denominator. F1 is blank if either ratio is undefined and zero if both ratios are zero.
* `depth_x` is the target depth. `achieved_depth_x` and `seed` come from the supplied metadata or the generated `lr/downsample/coverage.csv` or `sr/downsample/coverage.csv`. Unknown values stay blank.
* `callsets.csv` maps the benchmark input VCFs to their labels, callers and depths. Native tables and `callsets/<caller>/<label>/benchmark/` are under `benchmark/`. For a coverage plot, group the metrics by `library`, `callers` and `svtype` and plot each score against `depth_x`.

To change the stratification later, keep `callsets.csv` and `benchmark/` together and write a fresh report. Only Python is needed.

```bash
bash util_pipelines/examples/sv-depth.slurm.sh --report-only results/hifi-svdb \
  --length-bins 50,100,500,1000 --gene-bed coding=refs/cds.bed.gz \
  --outdir results/hifi-svdb-coding
```

## Cluster setup and restarts

1. Use coordinate-sorted, single-donor BAMs on the same reference. Set `--lr-sample` and `--sr-sample` to the respective read-group `SM` values if they differ from `HG002`. Set `--sex M` or `--sex F` for Sawfish copy number and OLWGS model selection when the CSV omits sex. HG002 defaults to `M`. The calling stage builds its own BAM indexes.
2. Verify the [reference defaults](../../../conf/references.config) on shared storage. For another donor, supply the matching `--truth-vcf` and `--truth-bed` together. `--fasta` accepts an uncompressed FASTA with an adjacent `.fai`. Align all caller resources to that assembly, including Sawfish CNV BEDs, Sniffles2 repeats and the TIDDIT index. GATK also needs the interval list, sequence dictionary, ploidy model and model shards described in [SV calling](../../sv-call/README.md).
3. Use `--call-config site-calls.config` for caller resources or settings such as `params.tiddit_assembly = false`. `--merge-config` applies only to merging. `--config` applies to all stages. Use absolute paths within configs. The driver manages labels, input sheets and output directories. Leave `settings_label` unset.
4. Put the output, work directory and container cache on cluster storage with capacity for published BAMs **and** working copies. Set `--work-dir` or `NXF_WORK` for scratch and `NXF_SINGULARITY_CACHEDIR` for your writable image cache. Work defaults to `<outdir>/work`. `UTIL_PIPELINES_DIR` or `--pipelines-dir` selects another checkout. The default profile is `slurm,singularity`. For a preloaded environment, set `SV_BENCHMARK_MODULES=0`.
5. Follow `slurm_logs/sv-depth-<jobid>.log` in the submission directory. If the launcher failed before creating `run.json`, resubmit the original command. If a workflow stage fails, keep the published files, `launch/` and the work directory. Repeat the command from the same directory with `--resume`. The driver skips completed stages and uses Nextflow's cache for the interrupted stage. It checks the original arguments, pipeline revision, Python version, and sizes and timestamps of explicit inputs. Use a fresh output directory if any resources or settings change, including defaults and files referenced inside configs.

See the pipeline documentation for [downsampling](../../downsample/README.md), [calling](../../sv-call/README.md), [merging](../../sv-merge/README.md) and [benchmarking](../README.md). Run `python3 -B -m unittest discover -s util_pipelines/tests -p 'test_sv_depth.py' -v` and repeat with `test_sv_olwgs.py` for the model tests. The optional archived HG002 comparison is skipped when its local data are absent.

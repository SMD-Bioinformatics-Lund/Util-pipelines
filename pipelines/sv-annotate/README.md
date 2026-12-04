# SV annotation and ranking

Annotate GRCh38 SVs with Ensembl VEP and AnnotSV. GENMOD 3.9 can score the annotated calls with Lund, Stockholm or a custom model.

## Input

Use the [example CSV](assets/samplesheet.csv) or the published `samplesheet.csv` from [SV calling](../sv-call/). Provide one coordinate-sorted, biallelic, single-sample VCF per row. `sample` must match its VCF header and `vcf` can be a plain or BGZF-compressed VCF. An optional unique `label` defaults to `sample`. Set `sex` to `1` or `M` for XY, `2` or `F` for XX, or `0` for unknown.

Annotation and benchmarking use the same [VCF ID check](../sv-benchmark/#input). Use the same frozen input VCF for both workflows to join GIAB decisions to scores.

```csv
sample,vcf,sex
HG002,calls/HG002.vcf.gz,1
```

Both `sv-call` and `sv-annotate` use the GRCh38 FASTA in the [shared reference config](../../conf/references.config). The FASTA must be uncompressed with an adjacent `.fai`. When calling uses a reference override, pass the same FASTA to annotation with `--fasta`.

### Default resources

The [default resource JSON](assets/resources.hopper-nallo.json) uses the OLWGS Hopper annotation paths and the complementary resources from the Lund Nallo configuration. The paths are for the cluster. Pass `--resources` with an [edited JSON](assets/resources.example.json) to select your own paths or database snapshots. Paths inside the JSON are absolute or relative to the JSON file.

| Evidence | Default source |
| --- | --- |
| Core annotation | Hopper's merged VEP 114 cache, LoFtool plugins, chromosome synonyms, indexed gnomAD v4.1 SV VCF and AnnotSV annotations. The corresponding tools are VEP 114.2 and AnnotSV 3.4.4. |
| Additional Lund evidence | Hopper's morbid-gene list, dbVar BEDs and headers, and short-read WGS LoqusDB export. |
| Stockholm-style allele frequencies | Lund Nallo's CoLoRSdb v1.2.0 and long-read gnomAD VCF. The Nallo config identifies the gnomAD test export by path. The population manifest records its checksum. |
| Stockholm-style gene and inheritance evidence | Lund Nallo's pLI values and reduced-penetrance gene list. VEP 114.2 uses the bundled `pLI.pm` when the configured plugin directory lacks a readable copy. |
| Stockholm-style local recurrence | The PacBio long-read WGS LoqusDB SV snapshot dated 2026-11-23 supplies case frequency through `Frq`. |

Use independent, dated LoqusDB exports for evaluation if the default exports include cases under study. Set `artefact_vcf` for Lund and the `LOQUSDB_LR` population source for Stockholm. The default paths come from OLWGS `configs/nextflow.hopper.config` at revision `36123d6`, the [pinned Lund Nallo configuration](https://github.com/SMD-Bioinformatics-Lund/config-files/tree/cc2c92e4938b2f85ee20a9d4b53a73689a976c43/nextflow/nallo), and the November 2026 LoqusDB snapshot.

### Custom resources

| Resource key | Required file or directory |
| --- | --- |
| `vep_cache` | Cache root containing `homo_sapiens_merged/<release>_GRCh38/` for the selected VEP release. |
| `vep_plugins` | Directory containing LoFtool for the selected VEP release and `LoFtool_scores.txt`. |
| `vep_synonyms` | VEP chromosome synonyms file for the reference. |
| `gnomad_sv` | GRCh38 gnomAD SV VCF in BGZF format with an adjacent `.tbi`. Use a source with INFO fields `AF`, `FREQ_HOMALT`, and `SVTYPE`. |
| `annotsv_db` | Prepared AnnotSV Human annotation root containing `Annotations_Human/`. |

Set `vep_version` to `"114.2"` for release 114 resources or `"115.2"` for release 115. Set `annotsv_version` to `"3.4.4"` or `"3.5.9"` to match the AnnotSV bundle. Custom JSON files that omit these fields use VEP 115.2 and AnnotSV 3.5.9. [Ensembl cache releases](https://static.ensembl.org/info/docs/tools/vep/script/vep_cache.html#cache)

For additional Lund scoring evidence, add any of these entries to the JSON.

| Optional keys | Resource |
| --- | --- |
| `omim_morbid` | OMIM morbid gene symbols, one per line. |
| `dbvar_del`, `dbvar_dup`, `dbvar_ins`, `dbvar_headers` | Supply all four together. Each type-specific BED has `chrom,start,end,dbvar,dbVar_status,CLNSIG,CLNASS,CLNACC` columns in that order, separated by tabs. The header file declares those INFO fields. |
| `artefact_vcf` | SVDB cohort export with `Obs` and `Frq` INFO fields for local frequency annotation. |
| `artefact_normalize_contigs` | Set to `true` to align chromosome names to the artefact VCF before querying. Use this for GRCh38 resources that differ in their `chr` prefix or mitochondrial name. |

[VEP cache setup](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html) · [AnnotSV resource setup](https://bigest-icube.fr/AnnotSV/downloads)

### Population frequencies

To configure population annotations, edit `population_sources` in the resource JSON. Use one entry per population database or cohort export. Set `version` to the exact release or snapshot label.

```json
"population_sources": [
    {
        "id": "GNOMAD_LR",
        "vcf": "refs/gnomad-lr.sv.vcf.gz",
        "assembly": "GRCh38",
        "version": "release-and-subset",
        "frequency_field": "AF",
        "frequency_kind": "allele_frequency",
        "count_field": "AC",
        "count_kind": "allele_count"
    },
    {
        "id": "LOCAL_COHORT",
        "vcf": "refs/held-out-cohort.vcf.gz",
        "assembly": "GRCh38",
        "version": "export-date",
        "frequency_field": "Frq",
        "frequency_kind": "case_frequency",
        "count_field": "Obs",
        "count_kind": "case_observations"
    }
]
```

Use plain or BGZF-compressed VCFs with reference-matching contig names. Set `normalize_contigs` to `true` for GRCh38 sources using the alternate `chr` prefix or mitochondrial name. Frequency and count fields must be numeric with VCF Number `1`, `A`, or `R`. An omitted field uses `null` and an associated kind of `unknown`. For regional sources, set `contigs` to the covered chromosome names in the reference FASTA. Use held-out cohort exports when evaluating independent samples.

By default, each declared contig length must match the calling FASTA after name normalization. LoqusDB exports write the largest observed database position into the VCF contig length field. The Hopper `LOQUSDB_LR` entry sets `"contig_length_kind": "observed_max"` for this convention. If you use an older resource JSON for the same GRCh38 export, add that setting to its LoqusDB entry. The observed maximum can be shorter than the reference chromosome. Both the reported maximum and every retained comparison allele must fit within the calling FASTA. [LoqusDB exporter](https://github.com/Clinical-Genomics/loqusdb/blob/b5b439db4dea2455afff75fca2f2eb3133768aee/loqusdb/commands/export.py#L111-L113)

Population preparation defaults to `"out_of_bounds": "error"`. The Hopper `GNOMAD_LR` export uses `"out_of_bounds": "exclude"` to skip individual comparison alleles whose coordinates fall outside the calling FASTA. The task warns and reports `alleles_out_of_bounds` as part of `preparation_counts` when it excludes any. Contig header validation still applies, and the task fails if these exclusions leave the source without usable alleles.

SVDB 2.12.2 selects a geometric match for supported DEL, INS, DUP, and INV alleles. Sources default to PASS or unfiltered records (`pass_only`) and a 50 bp minimum (`min_sv_size`). The optional `matching` object accepts `overlap` (0.7), `bnd_distance` (2,000 bp), `ins_distance` (50 bp), `ins_svlen_ratio` (0.8), and `ins_seq_similarity` (0). Source IDs start with a letter, allow letters, digits and underscores, and are uppercased in the output.

Each source adds `POP_<ID>_*` INFO fields for match status, frequency, count and source allele. A no-match result has missing frequency. Optionally set `frequency_info` to copy a matched frequency to the INFO name expected by a rank model. Each alias must be unique and available in the output header. Lund uses its existing VEP `gnomad_AF` and `AFRQ` inputs.

## Run

```bash
nextflow run pipelines/sv-annotate -profile slurm,singularity \
    --input samples.csv --outdir results/sv-annotate
```

Submit from the project directory containing the `util_pipelines/` checkout. The first two arguments set the samplesheet and output directory. Add Nextflow options after them, such as `-c sv-annotate.config` for site overrides. Set `UTIL_PIPELINES_DIR` to use another checkout or `NXF_WORK` to set the work directory. [Slurm launch script](../../examples/sv-annotate.slurm.sh)

```bash
mkdir -p slurm_logs
sbatch util_pipelines/examples/sv-annotate.slurm.sh \
    results/sv-call/samplesheet.csv results/sv-annotate \
    --rank_models lund,stockholm
```

The Slurm profile requests 10 CPUs and 50 GB for VEP, 2 CPUs and 20 GB for AnnotSV, and 2 CPUs and 10 GB for the Lund LoqusDB query, following the corresponding OLWGS Hopper tasks. Each request applies per sample. The Slurm template requests 4 CPUs and 4 GB for the Nextflow controller. Use `-c` to override task resources for a run.

### Select models and categories

Use `--rank_models lund,stockholm` to score both presets in one run. Nextflow stages both INIs from the checkout and verifies their pinned SHA-256 checksums before applying category selections. The default Lund INI is named v5.3 with internal version 5.1. The bundled Stockholm INI is the Clinical Genomics Nallo SV v1.1 model at revision `1b19127`. Its GitHub URL in `model.json` records its origin. Use `--rank_models custom.ini` for a local custom model. [Lund INI](assets/sv_rank_model_v5.3.ini) · [Bundled Stockholm INI](assets/grch38_rank_model_svs_-v1.1-.ini) · [Upstream Stockholm INI](https://github.com/Clinical-Genomics/reference-files/blob/1b19127064b554727754e18976fbfaf0051d04f7/nallo/rank_model/grch38_rank_model_svs_-v1.1-.ini)

To combine custom models and presets or disable categories, pass a JSON file as `--rank_models models.json`. Use a unique `label` for each output and either `preset` or `ini`. Relative INI paths resolve beside the JSON. Category names are case-sensitive and come from the selected INI's `[Categories]` section.

```json
[
    {"label": "lund", "preset": "lund"},
    {"label": "stockholm", "preset": "stockholm"},
    {"label": "stockholm-no-af", "preset": "stockholm", "disable_categories": ["allele_frequency"]},
    {"label": "custom", "ini": "custom-genmod.ini"}
]
```

Each configuration scores the same eligible alleles. Disabling a category removes its rules from that run's effective INI. GENMOD validates the remaining INFO and CSQ fields, so a custom INI can use VCF fields supplied by the input or the annotation stages.

### Stockholm resources

The Stockholm preset uses the shared annotation resources above. The enabled categories determine which additional resources it requires.

| Category | Additional resources |
| --- | --- |
| `allele_frequency` | Three `population_sources` entries. Set `frequency_info` to `gnomad_af` and `colorsdb_af` for allele frequency, and to `clinical_genomics_loqusFrq` for case frequency. Each entry specifies its own snapshot and the corresponding `frequency_field`. |
| `gene_intolerance_prediction` | `vep_pli` points to the pLI values TSV. VEP 114.2 can use the bundled plugin. For VEP 115.2, supply `pLI.pm` for that release in `vep_plugins`. The workflow adds the highest transcript pLI rounded to two decimal places. |
| `inheritance_models` | `genmod_reduced_penetrance` points to the gene list consumed by GENMOD. Each single-sample VCF is modeled as a proband with PED phenotype 2 and the sex from the samplesheet. |

The bundled `pLI.pm` comes from Ensembl VEP plugins release 114 at commit `449b545` and enables pLI for structural-variant transcript overlaps. Nextflow makes it available alongside the configured LoFtool files in the task directory. Supply a plugin with SV support when using your own copy. [Ensembl source](https://github.com/Ensembl/VEP_plugins/blob/449b545931ef4a47e0bc0e7b65db4cf27dc73256/pLI.pm) · [Apache 2.0 license](../../modules/local/vep/assets/release-114/LICENSE)

Mapped Stockholm frequency sources default to 70% reciprocal overlap, 1 kb breakend distance, 100 bp insertion distance and a 0.5 insertion length ratio. Supply per-source `matching` settings to reproduce a particular run or test other policies. A source's matching status stays available in `population.tsv`. The workflow exports base GENMOD scores for the singleton comparison. [Nallo matching defaults](https://github.com/genomic-medicine-sweden/nallo/blob/0.13.0/nextflow.config) · [Nallo inheritance stages](https://github.com/genomic-medicine-sweden/nallo/blob/0.13.0/subworkflows/local/rank_variants/main.nf)

## Output

Ranks are computed for PASS and unfiltered SVs with VEP consequences. The ranked VCF retains the input alleles and genotypes, with `RankScore` and `RankResult` added to INFO.

| Path under `--outdir` | Contents |
| --- | --- |
| `samples/<label>/ranked.vcf.gz` | Coordinate-sorted annotated VCF and adjacent Tabix index. |
| `samples/<label>/ranked.tsv` | Variants in decreasing score order, with the original component vector and one column per named category. |
| `samples/<label>/rank_coverage.tsv`, `ranking.json` | INFO and CSQ coverage, disabled categories, and checksums linking scores to the effective model and frozen query. |
| `samples/<label>/query_ids.tsv`, `query_identity.json` | Original and effective allele IDs in input order and a checksum of the prepared callset. |
| `samples/<label>/annotsv.tsv` | Native AnnotSV report. |
| `samples/<label>/breakends.vcf.gz` | Breakend records in a separate indexed VCF. |
| `samples/<label>/unannotated.vcf.gz` | Indexed VCF of eligible non-breakends without VEP consequences. |
| `samples/<label>/population.tsv` | One row per ranked variant and population source when configured. |
| `population_sources/<ID>.json` | Release, checksum, match settings, and preparation counts for each configured source. |
| `rank_models/<model>/rank_model.ini`, `model.json` | Effective configuration, source and effective model checksums, and enabled and disabled categories. |
| `samplesheet.csv` | Published ranked VCF paths for downstream analysis. |

With an explicit `--rank_models` selection, the rank files are under `samples/<label>/models/<model>/` and `rankings.csv` lists the VCFs with their model labels. Select one model's rows when using that index as a downstream samplesheet. The [GIAB rank report](../sv-benchmark/#compare-rank-scores) reads saved score tables and benchmark decisions.

For known clinical SVs, identify candidate alleles from review windows and compare both presets directly on Hopper. [Clinical evaluation inputs, Slurm commands and outputs](clinical-evaluation.md)

# SV annotation and ranking

Annotate GRCh38 SVs with Ensembl VEP, AnnotSV and the configured population sources. GENMOD 3.9 defaults to a technology-specific Lund model and supports explicit Stockholm and custom models.

## Input

Use the [example CSV](assets/samplesheet.csv) or the published `samplesheet.csv` from [SV calling](../sv-call/). Provide one coordinate-sorted, biallelic, single-sample VCF per row. `sample` must match its VCF header and `vcf` can be a plain or BGZF-compressed VCF. Use distinct labels when the same sample appears in two callsets. Set `sex` to `1` or `M` for XY, `2` or `F` for XX, or `0` for unknown.

For default ranking, set `technology` to `hifi` or `shortread` on each row. The calling aliases `lr`, `lrhmw` and `sr` also work. A mixed sheet selects the model per row. An explicit `--rank_models` applies the selected models to every row and works with older sheets that lack technology.

Annotation and benchmarking use the same [VCF ID check](../sv-benchmark/#input). Use the same frozen input VCF for both workflows to join GIAB decisions to scores.

```csv
sample,label,vcf,sex,technology
HG002,HG002-HiFi,calls/HG002.hifi.vcf.gz,1,hifi
HG002,HG002-SR,calls/HG002.sr.vcf.gz,1,shortread
```

Both `sv-call` and `sv-annotate` use the GRCh38 FASTA in the [shared reference config](../../conf/references.config). The FASTA must be uncompressed with an adjacent `.fai`. When calling uses a reference override, pass the same FASTA to annotation with `--fasta`.

### Default resources

The [default resource JSON](assets/resources.hopper-nallo.json) uses the OLWGS Hopper annotation paths and the complementary resources from the Lund Nallo configuration. The paths are for the cluster. Pass `--resources` with an [edited JSON](assets/resources.example.json) to select your own paths or database snapshots. Paths inside the JSON are absolute or relative to the JSON file.

| Evidence | Default source |
| --- | --- |
| Core annotation | Hopper's merged VEP 114 cache, LoFtool plugins, chromosome synonyms, indexed gnomAD v4.1 SV VCF and AnnotSV annotations. The corresponding tools are VEP 114.2 and AnnotSV 3.4.4. |
| Additional Lund evidence | Hopper's morbid-gene list, dbVar BEDs and headers, and short-read WGS LoqusDB export. |
| HiFi frequency evidence | gnomAD LR v0.1 AoU and HGSVC/HPRC, and PacBio LoqusDB 2026-11-23. The two gnomAD sources provide `AF` and `AC`. LoqusDB provides case frequency `Frq` and observations `Obs`. |
| Additional population evidence | CoLoRSdb v1.2.0, the Nallo gnomAD LR site export used by the Stockholm preset, and Genome of Sweden SV 0.2 (288 samples, `AF_POP` and `AC`). |
| Gene and inheritance evidence | Lund Nallo's pLI values and reduced-penetrance gene list. VEP 114.2 uses the bundled `pLI.pm` when the configured plugin directory lacks a readable copy. |

Every scored sample gets the configured evidence. Use independent, dated LoqusDB exports for evaluation if the default exports include cases under study. Set `artefact_vcf` for the short-read export and `LOQUSDB_LR` for the HiFi export. The latter is also used by the Stockholm preset. The default paths come from OLWGS `configs/nextflow.hopper.config` at revision `36123d6`, the [pinned Lund Nallo configuration](https://github.com/SMD-Bioinformatics-Lund/config-files/tree/cc2c92e4938b2f85ee20a9d4b53a73689a976c43/nextflow/nallo), and the November 2026 LoqusDB snapshot.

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

Each source adds `POP_<ID>_*` INFO fields for match status, frequency, count and source allele. A no-match result has missing frequency. Optionally set `frequency_info` to copy a matched frequency to the INFO name expected by a rank model. Each alias must be unique and available in the output header. The VEP `gnomad_AF` and short-read LoqusDB `AFRQ` fields remain available for short-read scoring and comparison.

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

| Default technology | Model | Frequency inputs |
| --- | --- | --- |
| `shortread` | `lund-shortread` | VEP gnomAD SV and OLWGS short-read LoqusDB `AFRQ`. |
| `hifi` | `lund-hifi` | gnomAD LR AoU, gnomAD LR HGSVC/HPRC and the PacBio LoqusDB case frequency. |

Both technology defaults disable the Lund `variant_type` category containing the INV and BND penalties. The annotation pipeline writes breakends separately before scoring. The HiFi model takes the lowest frequency score across its three selected sources. It uses the Lund allele-frequency bins for each gnomAD LR source (−12 from 2%) and the Lund 3.5% common-frequency cutoff for LR LoqusDB. Missing values use the Lund +6 default.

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

### Compare AnnotSV with and without ClinVar

Add `--annotsv_compare_clinvar` to an annotation run to keep both results in the same `annotated.vcf.gz` and every `ranked.vcf.gz`. The usual rank model still uses the standard class. The flag defaults to off.

| Per-allele INFO | Standard AnnotSV | Without direct ClinVar evidence |
| --- | --- | --- |
| ACMG class | `ACMG_class` | `ACMG_class_no_clinvar` |
| Subtotal | `AnnotSV_ranking_score` | `AnnotSV_ranking_score_no_clinvar` |
| Criteria | `AnnotSV_ranking_criteria` | `AnnotSV_ranking_criteria_no_clinvar` |

Use the class fields for the Lund bonus. Each class of 4 or 5 earns 3 points. For example, a change from 5 to 3 removes 3 points, while 5 to 4 leaves the bonus unchanged. Unclassified alleles have missing values. Use `utils::URLdecode()` in R to read the percent-encoded criteria.

```bash
bcftools query -f '%ID\t%INFO/ACMG_class\t%INFO/ACMG_class_no_clinvar\t%INFO/AnnotSV_ranking_score\t%INFO/AnnotSV_ranking_score_no_clinvar\n' \
    samples/HG002-HiFi/annotated.vcf.gz
```

The workflow makes one private copy of the prepared AnnotSV database in the work directory. It filters GRCh38 `CLN:` records from pathogenic SV, benign SV and pathogenic SNV/indel tracks, retaining independent evidence at the same coordinates. A second native AnnotSV run per sample lets other criteria take effect. Both passes use the same tool version and settings. The native reports are `annotsv.tsv` and `annotsv.no_clinvar.tsv`. See `pipeline_info/annotsv.no_clinvar.json` for record counts per track.

To **score** a model with the second class, set `annotsv_exclude_clinvar` to `true` in its `--rank_models` JSON entry. This automatically enables both annotations for all models. It redirects the active `Annot_sv` rule from `ACMG_class` to `ACMG_class_no_clinvar`. The separate Lund dbVar rule remains active unless you disable `Clinical_significance`. Other sources can still contain overlapping evidence.

```json
[
    {"label": "lund-hifi", "preset": "lund-hifi"},
    {"label": "no-dbvar", "preset": "lund-hifi", "disable_categories": ["Clinical_significance"]},
    {"label": "no-clinvar-no-separate-dbvar", "preset": "lund-hifi", "disable_categories": ["Clinical_significance"], "annotsv_exclude_clinvar": true}
]
```

### Compare AnnotSV with and without ClinVar and dbVar

Use `--annotsv_compare_clinvar_dbvar` to keep standard AnnotSV and add a native pass excluding both sources. Like the rest of `sv-annotate`, this processes **every row** in the input CSV. Use a public-only sheet for the HG002 and ClinVar comparison. The Slurm wrapper uses `-resume`. Keep the previous launch directory and `NXF_WORK` to reuse cached VEP and standard AnnotSV tasks.

```bash
sbatch util_pipelines/examples/sv-annotate.slurm.sh \
    public.csv results/annotsv-no-clinvar-dbvar \
    --rank_models lund-hifi,stockholm --annotsv_compare_clinvar_dbvar
```

The extra pass removes GRCh38 ClinVar and dbVar source rows from the pathogenic and benign tracks, including ClinVar SNV/indel evidence. Other sources at the same coordinates remain. Each filtered pass uses one private database copy shared across the samples. Supply both comparison flags for three reports per sample.

- `samples/<label>/annotsv.no_clinvar_dbvar.tsv` contains the filtered AnnotSV report.
- `pipeline_info/annotsv.no_clinvar_dbvar.json` counts retained and removed BED rows by track and source.
- Annotated and ranked VCFs add `ACMG_class_no_clinvar_dbvar`, `AnnotSV_ranking_score_no_clinvar_dbvar` and `AnnotSV_ranking_criteria_no_clinvar_dbvar` alongside the standard fields.

**Preset scores stay unchanged.** To score the filtered class and also omit Lund's separate dbVar points, use this `--rank_models` JSON. The model option activates the extra pass automatically. Each model can select one filtered class.

```json
[
    {"label": "lund-hifi", "preset": "lund-hifi"},
    {"label": "lund-hifi-no-clinvar-dbvar", "preset": "lund-hifi", "annotsv_exclude_clinvar_dbvar": true, "disable_categories": ["Clinical_significance"]}
]
```

### Compare models on the same calls

The [comparison configuration](assets/rank-models.comparison.json) scores each callset with six models from one annotation pass.

| Question | Compare |
| --- | --- |
| What changes when selecting different frequency databases? | `lund-hifi` vs `lund-stockholm-sources` on the same HiFi input. Both use the same Lund bins and other scoring rules. The latter uses CoLoRSdb, the Stockholm gnomAD LR site export and the same PacBio LoqusDB. |
| What changes beyond frequency? | `lund-hifi` vs `stockholm-hifi-sources` on the same input. Both use the same three frequency rules. Native `stockholm` shows the combined comparison. |
| How do the Lund queues differ by technology? | Compare HiFi and short-read inputs under `lund-shortread` for a common policy. Then compare their respective `lund-hifi` and `lund-shortread` results. The historical `lund` preset supplies an additional baseline. |

In a model JSON entry, `frequency_panel` replaces its `allele_frequency` rules with harmonized Lund bins. Select `hifi`, `stockholm` (Stockholm sources with Lund bins), or `hifi-aou` (AoU and PacBio LoqusDB). An explicit `stockholm` preset without a panel uses the pinned native Stockholm rules. The selected panel is recorded in `model.json`.

### Rescore saved annotations

Keep the launch directory, work directory and original input sheet when changing models in an annotation run. Use `-resume` and a new output directory to reuse VEP, AnnotSV and population matches. When a population snapshot or match configuration changes, `-resume` can reuse the unchanged annotation stages and source matches.

For score-only exploration, use `samples/<label>/annotated.vcf.gz`. It contains the same evidence sent to GENMOD and retains values from the individual population sources. Use an effective `rank_model.ini` or an edited copy with GENMOD 3.9.

```bash
gzip -dc samples/HG002-HiFi/annotated.vcf.gz > annotated.vcf
genmod score --family_id HG002 --score_config rank_model.ini \
    --rank_results --outfile rescored.vcf annotated.vcf
```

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
| `samples/<label>/annotated.vcf.gz` | Indexed, model-free GENMOD input with all configured evidence. |
| `samples/<label>/ranked.vcf.gz` | Coordinate-sorted annotated VCF and adjacent Tabix index. |
| `samples/<label>/ranked.tsv` | Variants in decreasing score order, with the original component vector and one column per named category. |
| `samples/<label>/rank_coverage.tsv`, `ranking.json` | INFO and CSQ coverage, disabled categories, and checksums linking scores to the effective model and frozen query. |
| `samples/<label>/query_ids.tsv`, `query_identity.json` | Original and effective allele IDs in input order and a checksum of the prepared callset. |
| `samples/<label>/annotsv.tsv` | Native AnnotSV report. |
| `samples/<label>/breakends.vcf.gz` | Breakend records in a separate indexed VCF. |
| `samples/<label>/unannotated.vcf.gz` | Indexed VCF of eligible non-breakends without VEP consequences. |
| `samples/<label>/population.tsv` | One row per ranked variant and population source when configured. |
| `population_sources/<ID>.json` | Path, release, checksum, field definitions, match settings and preparation counts for each configured population source. |
| `rank_models/<model>/rank_model.ini`, `model.json` | Effective configuration, source and effective model checksums, and enabled and disabled categories. |
| `samplesheet.csv` | Published ranked VCF paths for downstream analysis. |

With an explicit `--rank_models` selection, the rank files are under `samples/<label>/models/<model>/` and `rankings.csv` lists the VCFs with their model labels. Select one model's rows when using that index as a downstream samplesheet. The [GIAB rank report](../sv-benchmark/#compare-rank-scores) reads saved score tables and benchmark decisions.

For known clinical SVs, identify candidate alleles from review windows and compare both presets directly on Hopper. [Clinical evaluation inputs, Slurm commands and outputs](clinical-evaluation.md)

import groovy.json.JsonSlurper

include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { QUERY_IDS } from '../../modules/local/query_ids/main'
include { ANNOTATION_PREPARE } from '../../modules/local/annotation_prepare/main'
include { VEP_SV } from '../../modules/local/vep/main'
include {
    ANNOTSV
    ANNOTSV as ANNOTSV_NO_CLINVAR
    ANNOTSV as ANNOTSV_NO_CLINVAR_DBVAR
    PREPARE_ANNOTSV_NO_CLINVAR
    PREPARE_ANNOTSV_NO_CLINVAR as PREPARE_ANNOTSV_NO_CLINVAR_DBVAR
} from '../../modules/local/annotsv/main'
include { SVDB_QUERY } from '../../modules/local/svdb_query/main'
include { LUND_ENRICH } from '../../modules/local/lund_enrich/main'
include { RANK_MODEL } from '../../modules/local/rank_model/main'
include { GENMOD_MODELS } from '../../modules/local/genmod_models/main'
include { GENMOD_SCORE } from '../../modules/local/genmod_score/main'
include { RANK_EXPORT } from '../../modules/local/rank_export/main'
include { ANNOTATED_VCF } from '../../modules/local/annotated_vcf/main'
include { ANNOTATE_POPULATION } from '../../subworkflows/local/annotate_population'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()
    log.info paramsSummaryLog(workflow)
    saveRunSettings(workflow, params)

    def aliases = [hifi: 'hifi', lr: 'hifi', lrhmw: 'hifi', shortread: 'shortread', sr: 'shortread']
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'vcf',
                              null, ['technology']).collect { meta, vcf ->
        def technology = aliases[meta.technology?.toLowerCase(Locale.ROOT)]
        if (params.rank_models == null && !technology) {
            error "Default ranking requires technology hifi or shortread for '${meta.id}'. Set technology in the CSV or select --rank_models explicitly."
        }
        tuple(meta + [technology: technology ?: meta.technology], vcf)
    }
    def ref = referenceFiles(params.fasta)
    def scripts = file("${projectDir}/../../modules/local")
    def resources = annotationResources(params.resources, scripts)
    def defaultPresets = params.rank_models == null ?
        rows.collect { meta, vcf -> "lund-${meta.technology}".toString() }.unique() : []
    def models = rankModels(params.rank_models, defaultPresets)
    def compareClinvar = params.annotsv_compare_clinvar || models.any { model, ini -> model.annotsv_exclude_clinvar }
    def compareBoth = params.annotsv_compare_clinvar_dbvar || models.any { model, ini -> model.annotsv_exclude_clinvar_dbvar }
    def vep_resources = [resources.vep_cache, resources.vep_plugins, resources.vep_synonyms,
                         resources.gnomad_sv, resources.gnomad_index]
    def site_pli = resources.vep_plugins.resolve('pLI.pm').toFile()
    def has_site_pli = site_pli.isFile() && site_pli.canRead() && site_pli.length() > 0
    def bundled_pli = resources.tools.vep[0] == '114.2' && !has_site_pli ?
        scripts.resolve('vep/assets/release-114/pLI.pm') : []
    def model_resources = [
        vep_pli: resources.vep_pli && (has_site_pli || bundled_pli),
        genmod_reduced_penetrance: resources.genmod_reduced_penetrance != null,
        population_frequency_info: resources.population_sources.findAll { source, vcf -> source.frequency_field }
            .collectMany { source, vcf -> ["POP_${source.id}_FREQ".toString(), source.frequency_info].findAll() }
    ]
    def enrichment_scripts = ['enrich.py', 'annotsv_join.py'].collect { scripts.resolve("lund_enrich/bin/${it}") }
    def dbvar = ['dbvar_del', 'dbvar_dup', 'dbvar_ins', 'dbvar_headers'].collect { resources[it] ?: [] }

    RANK_MODEL(channel.fromList(models), channel.value(model_resources),
               channel.value(scripts.resolve('rank_model/bin/prepare_model.py')))
    // Populate configured evidence once so model changes can reuse the same annotation.
    requirements = channel.value([pli: model_resources.vep_pli, inheritance: model_resources.genmod_reduced_penetrance])

    QUERY_IDS(channel.fromList(rows), channel.value(scripts.resolve('query_ids/bin/query_ids.py')))
    ANNOTATION_PREPARE(QUERY_IDS.out.vcf, channel.value(ref[1]),
                       channel.value(scripts.resolve('annotation_prepare/bin/prepare.py')), requirements)
    variants = ANNOTATION_PREPARE.out.variants
    VEP_SV(variants, channel.value(ref), channel.value(vep_resources), channel.value(resources.tools.vep),
           requirements.map { it.pli ? tuple(resources.vep_pli, bundled_pli) : tuple([], []) })
    ANNOTSV(variants, channel.value(resources.annotsv_db), channel.value(resources.tools.annotsv))

    annotated = variants.join(VEP_SV.out.vcf, failOnMismatch: true)
                        .join(ANNOTSV.out.tsv, failOnMismatch: true)
    if (resources.artefact_vcf) {
        SVDB_QUERY(variants, channel.value(resources.artefact_vcf),
                   channel.value(resources.artefact_normalize_contigs),
                   channel.value(scripts.resolve('population/bin/contig_aliases.py')))
        annotated = annotated.join(SVDB_QUERY.out.vcf, failOnMismatch: true)
    } else {
        annotated = annotated.map { meta, vcf, vep, annotsv -> tuple(meta, vcf, vep, annotsv, []) }
    }
    filtered_reports = channel.empty()
    no_clinvar_dbvar_reports = channel.empty()
    filter_manifest = channel.empty()
    filter_script = channel.value(scripts.resolve('annotsv/bin/exclude_clinvar.py'))
    if (compareClinvar) {
        PREPARE_ANNOTSV_NO_CLINVAR(channel.value(resources.annotsv_db), filter_script, false)
        ANNOTSV_NO_CLINVAR(variants, PREPARE_ANNOTSV_NO_CLINVAR.out.db, channel.value(resources.tools.annotsv))
        filtered_reports = ANNOTSV_NO_CLINVAR.out.tsv
        filter_manifest = PREPARE_ANNOTSV_NO_CLINVAR.out.manifest
        annotated = annotated.join(filtered_reports, failOnMismatch: true)
    } else {
        annotated = annotated.map { meta, vcf, vep, annotsv, artefact -> tuple(meta, vcf, vep, annotsv, artefact, []) }
    }
    if (compareBoth) {
        PREPARE_ANNOTSV_NO_CLINVAR_DBVAR(channel.value(resources.annotsv_db), filter_script, true)
        ANNOTSV_NO_CLINVAR_DBVAR(variants, PREPARE_ANNOTSV_NO_CLINVAR_DBVAR.out.db, channel.value(resources.tools.annotsv))
        no_clinvar_dbvar_reports = ANNOTSV_NO_CLINVAR_DBVAR.out.tsv
        filter_manifest = filter_manifest.mix(PREPARE_ANNOTSV_NO_CLINVAR_DBVAR.out.manifest)
        annotated = annotated.join(no_clinvar_dbvar_reports, failOnMismatch: true)
    } else {
        annotated = annotated.map { row -> tuple(*row, []) }
    }
    LUND_ENRICH(annotated, channel.value(enrichment_scripts),
                channel.value(resources.omim_morbid ?: []), channel.value(dbvar),
                requirements.map { it.pli })
    scoring_input = LUND_ENRICH.out.vcf
    population_evidence = channel.empty()
    population_manifests = channel.empty()
    if (resources.population_sources) {
        ANNOTATE_POPULATION(scoring_input, resources.population_sources, ref[1], scripts.resolve('population/bin'))
        scoring_input = ANNOTATE_POPULATION.out.vcf
        population_evidence = ANNOTATE_POPULATION.out.evidence
        population_manifests = ANNOTATE_POPULATION.out.manifests
    }
    if (resources.genmod_reduced_penetrance) {
        inheritance = scoring_input.combine(requirements).branch { meta, vcf, required ->
            modeling: required.inheritance
                return tuple(meta, vcf)
            passthrough: true
                return tuple(meta, vcf)
        }
        GENMOD_MODELS(inheritance.modeling, channel.value(resources.genmod_reduced_penetrance),
                      channel.value(scripts.resolve('genmod_models/bin/model_evidence.py')))
        scoring_input = inheritance.passthrough.mix(GENMOD_MODELS.out.vcf)
    }

    ANNOTATED_VCF(scoring_input)
    rank_input = scoring_input.join(QUERY_IDS.out.identity, failOnMismatch: true)
        .combine(RANK_MODEL.out.model)
        .filter { meta, vcf, mapping, identity, label, ini, manifest ->
            params.rank_models != null || label == "lund-${meta.technology}"
        }
        .map { meta, vcf, mapping, identity, label, ini, manifest ->
            tuple(meta + [model: label], vcf, ini, manifest, identity)
        }
    GENMOD_SCORE(rank_input.map { meta, vcf, ini, manifest, identity -> tuple(meta, vcf, ini) })
    export_input = rank_input.map { meta, vcf, ini, manifest, identity -> tuple(meta, vcf, manifest, identity) }
    RANK_EXPORT(export_input.join(GENMOD_SCORE.out.vcf, failOnMismatch: true),
                channel.value(scripts.resolve('rank_export/bin/export_ranks.py')))

    rank_rows = RANK_EXPORT.out.ranks.map { meta, vcf, tbi, scores, coverage, provenance ->
        def row = [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex, technology: meta.technology ?: '']
        params.rank_models != null ? row + [model: meta.model] : row
    }
    rank_details = RANK_EXPORT.out.ranks.map { meta, vcf, tbi, scores, coverage, provenance ->
        tuple(meta, tbi, scores, coverage, provenance)
    }

    publish:
    ranks = rank_rows
    details = rank_details
    annotations = ANNOTATED_VCF.out.vcf
    rank_models = RANK_MODEL.out.model
    query_ids = QUERY_IDS.out.identity
    breakends = ANNOTATION_PREPARE.out.breakends
    unannotated = LUND_ENRICH.out.unannotated
    annotsv = ANNOTSV.out.tsv
    annotsv_no_clinvar = filtered_reports
    annotsv_no_clinvar_dbvar = no_clinvar_dbvar_reports
    annotsv_filter = filter_manifest
    population = population_evidence
    population_sources = population_manifests
}

output {
    ranks {
        path { row -> rankingDirectory(row.label, row.model) }
        index {
            path (params.rank_models != null ? 'rankings.csv' : 'samplesheet.csv')
            header true
        }
    }
    details {
        path { meta, tbi, scores, coverage, provenance -> rankingDirectory(meta.id, meta.model) }
    }
    annotations {
        path { meta, vcf, tbi -> "samples/${meta.id}/" }
    }
    rank_models {
        path { label, ini, manifest -> "rank_models/${label}/" }
    }
    query_ids {
        path { meta, mapping, identity -> "samples/${meta.id}/" }
    }
    breakends {
        path { meta, vcf, tbi -> "samples/${meta.id}/" }
    }
    unannotated {
        path { meta, vcf, tbi -> "samples/${meta.id}/" }
    }
    annotsv {
        path { meta, tsv -> "samples/${meta.id}/" }
    }
    annotsv_no_clinvar {
        path { meta, tsv -> tsv >> "samples/${meta.id}/annotsv.no_clinvar.tsv" }
    }
    annotsv_no_clinvar_dbvar {
        path { meta, tsv -> tsv >> "samples/${meta.id}/annotsv.no_clinvar_dbvar.tsv" }
    }
    annotsv_filter {
        path 'pipeline_info/'
    }
    population {
        path { meta, tsv -> "samples/${meta.id}/" }
    }
    population_sources {
        path { manifest -> manifest >> "population_sources/${manifest.name}" }
    }
}

def rankingDirectory(label, model) {
    model && params.rank_models != null ? "samples/${label}/models/${model}/" : "samples/${label}/"
}

def rankModels(value, defaultPresets) {
    def lund = [
        asset: 'sv_rank_model_v5.3.ini',
        sha256: '541c9a9d5cb7677cae6a1d55912298858733c3d80bd34ed2ee3c077cb3ca4478'
    ]
    def presets = [
        lund: lund,
        'lund-shortread': lund + [disable_categories: ['variant_type']],
        'lund-hifi': lund + [disable_categories: ['variant_type'], frequency_panel: 'hifi'],
        stockholm: [
            asset: 'grch38_rank_model_svs_-v1.1-.ini',
            upstream: 'https://raw.githubusercontent.com/Clinical-Genomics/reference-files/1b19127064b554727754e18976fbfaf0051d04f7/nallo/rank_model/grch38_rank_model_svs_-v1.1-.ini',
            sha256: 'f45f4326ef43e9498bd7140ac981b925c10f58aaf6b68dc0d6f075f8a8c3d60e'
        ]
    ]
    def base = launchDir
    def names = value == null ? defaultPresets : value.split(',').collect { it.trim() }
    def raw
    if (names && names.every { it in presets }) {
        raw = names.collect { [label: it, preset: it] }
    } else if (value.toLowerCase(Locale.ROOT).endsWith('.ini')) {
        raw = [[label: 'custom', ini: value]]
    } else {
        def config = inputPath(value, launchDir, '--rank_models (presets, a GENMOD INI or a model JSON)')
        base = config.parent
        raw = new JsonSlurper().parse(config.toFile())
    }
    if (!(raw instanceof List) || !raw) {
        error '--rank_models JSON must be a nonempty array of scoring configurations'
    }

    def labels = [] as Set
    raw.collect { entry ->
        def switches = ['annotsv_exclude_clinvar', 'annotsv_exclude_clinvar_dbvar']
        if (!(entry instanceof Map) || entry.keySet() - ['label', 'preset', 'ini', 'disable_categories', 'frequency_panel'] - switches) {
            error 'Rank configurations support label, preset or ini, disable_categories, frequency_panel, annotsv_exclude_clinvar and annotsv_exclude_clinvar_dbvar'
        }
        def label = entry.label
        if (!(label instanceof String) || !(label ==~ /[A-Za-z0-9][A-Za-z0-9_.-]{0,62}/) || !labels.add(label)) {
            error 'Rank configuration labels must be unique and contain up to 63 letters, digits, dots, underscores or hyphens'
        }
        if (entry.containsKey('preset') == entry.containsKey('ini') ||
                (entry.containsKey('preset') && !(entry.preset in presets)) ||
                (entry.containsKey('ini') && !(entry.ini instanceof String))) {
            error "Rank configuration '${label}' needs a known preset (${presets.keySet().join(', ')}) or a path in ini"
        }
        def disabled = entry.get('disable_categories', [])
        if (!(disabled instanceof List) || disabled.any { !(it instanceof String) || !it.trim() } ||
                disabled.toSet().size() != disabled.size()) {
            error "disable_categories for '${label}' must be an array of unique category names"
        }
        def spec = presets[entry.preset] ?: [:]
        if (entry.containsKey('frequency_panel') &&
                (!(entry.frequency_panel instanceof String) || !entry.frequency_panel.trim())) {
            error "frequency_panel for '${label}' must be a nonempty string"
        }
        def model = [label: label, disable_categories: ((spec.disable_categories ?: []) + disabled).unique(),
                     frequency_panel: entry.frequency_panel ?: spec.frequency_panel]
        switches.each { key ->
            if (entry.containsKey(key) && !(entry[key] instanceof Boolean)) {
                error "${key} for '${label}' must be true or false"
            }
            if (entry[key]) {
                model[key] = true
            }
        }
        if (switches.every { model[it] }) {
            error "Select only one filtered AnnotSV class per model for '${label}'"
        }
        if (spec) {
            def ini = file("${projectDir}/assets/${spec.asset}", checkIfExists: true)
            def provenance = [source: spec.upstream ?: ini.toString(), sha256: spec.sha256, preset: entry.preset]
            return tuple(model + provenance, ini)
        }
        def ini = inputPath(entry.ini, base, "INI for rank configuration '${label}'")
        tuple(model + [source: ini.toString()], ini)
    }
}

def annotationResources(value, modules) {
    def config = inputPath(value, launchDir, '--resources')
    def resources = new JsonSlurper().parse(config.toFile())
    def directories = ['vep_cache', 'vep_plugins', 'annotsv_db']
    def required = directories + ['vep_synonyms', 'gnomad_sv']
    def dbvar = ['dbvar_del', 'dbvar_dup', 'dbvar_ins', 'dbvar_headers']
    def optional = dbvar + ['omim_morbid', 'artefact_vcf', 'vep_pli', 'genmod_reduced_penetrance']
    def defaults = [vep: '115.2', annotsv: '3.5.9']
    def version_keys = defaults.keySet().collect { "${it}_version".toString() }
    def allowed = required + optional + version_keys + ['population_sources', 'artefact_normalize_contigs']
    if (!(resources instanceof Map) || !resources.keySet().every { it in allowed }) {
        error '--resources must be a JSON object with the keys documented in the annotation README'
    }
    def tools = defaults.collectEntries { tool, default_version ->
        def key = "${tool}_version".toString()
        def version = resources.get(key, default_version)
        def images = new JsonSlurper().parse(modules.resolve("${tool}/containers.json").toFile())
        if (!images.containsKey(version)) {
            error "${key} must be one of ${images.keySet().join(', ')}"
        }
        [(tool): tuple(version, images[version])]
    }
    def normalize_artefacts = resources.get('artefact_normalize_contigs', false)
    if (!(normalize_artefacts instanceof Boolean)) {
        error 'artefact_normalize_contigs must be true or false'
    }
    if (dbvar.any { resources[it] } && !dbvar.every { resources[it] }) {
        error 'Provide all four dbVar resources together'
    }
    def paths = (required + optional.findAll { resources[it] }).collectEntries { key ->
        [(key): inputPath(resources[key], config.parent, key, key in directories)]
    }
    paths.gnomad_index = inputPath("${paths.gnomad_sv}.tbi", config.parent, 'gnomAD VCF index')
    paths.population_sources = populationInputs(resources.get('population_sources', []), config.parent)
    paths.artefact_normalize_contigs = normalize_artefacts
    paths.tools = tools
    paths
}

def populationInputs(sources, base) {
    if (!(sources instanceof List)) {
        error 'population_sources must be a list of source objects'
    }
    def names = [] as Set
    def frequency_keys = [] as Set
    sources.collect { source ->
        if (!(source instanceof Map) || !(source.id instanceof String) || !(source.id ==~ /[A-Za-z][A-Za-z0-9_]{0,47}/)) {
            error 'Population source ids must start with a letter and use only letters, digits and underscores (up to 48 characters)'
        }
        def id = source.id.toUpperCase(Locale.ROOT)
        if (!names.add(id)) {
            error "Duplicate population source id '${id}'"
        }
        if (!(source.vcf instanceof String)) {
            error "Population source '${id}' requires a VCF path"
        }
        if (source.frequency_info != null &&
                (!(source.frequency_info instanceof String) || !frequency_keys.add(source.frequency_info))) {
            error "Population source '${id}' requires a unique frequency_info name"
        }
        def vcf = inputPath(source.vcf, base, "population VCF for ${id}")
        def settings = source.findAll { key, value -> key != 'vcf' } + [id: id, source_path: vcf.toString()]
        tuple(settings, vcf)
    }
}

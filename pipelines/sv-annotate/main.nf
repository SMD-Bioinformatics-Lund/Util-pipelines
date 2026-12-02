import groovy.json.JsonSlurper

include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { ANNOTATION_PREPARE } from '../../modules/local/annotation_prepare/main'
include { VEP_SV } from '../../modules/local/vep/main'
include { ANNOTSV } from '../../modules/local/annotsv/main'
include { SVDB_QUERY } from '../../modules/local/svdb_query/main'
include { LUND_ENRICH } from '../../modules/local/lund_enrich/main'
include { GENMOD_SCORE } from '../../modules/local/genmod_score/main'
include { RANK_EXPORT } from '../../modules/local/rank_export/main'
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

    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'vcf')
    def ref = referenceFiles(params.fasta)
    def resources = annotationResources(params.resources)
    def scripts = file("${projectDir}/../../modules/local")
    def model = file("${projectDir}/assets/sv_rank_model_v5.3.ini")
    def vep_resources = [resources.vep_cache, resources.vep_plugins, resources.vep_synonyms,
                         resources.gnomad_sv, resources.gnomad_index]
    def enrichment_scripts = ['enrich.py', 'annotsv_join.py'].collect { scripts.resolve("lund_enrich/bin/${it}") }
    def dbvar = ['dbvar_del', 'dbvar_dup', 'dbvar_ins', 'dbvar_headers'].collect { resources[it] ?: [] }

    ANNOTATION_PREPARE(channel.fromList(rows), channel.value(ref[1]),
                       channel.value(scripts.resolve('annotation_prepare/bin/prepare.py')))
    variants = ANNOTATION_PREPARE.out.variants
    VEP_SV(variants, channel.value(ref), channel.value(vep_resources))
    ANNOTSV(variants, channel.value(resources.annotsv_db))

    annotated = variants.join(VEP_SV.out.vcf, failOnMismatch: true)
                        .join(ANNOTSV.out.tsv, failOnMismatch: true)
    if (resources.artefact_vcf) {
        SVDB_QUERY(variants, channel.value(resources.artefact_vcf))
        annotated = annotated.join(SVDB_QUERY.out.vcf, failOnMismatch: true)
    } else {
        annotated = annotated.map { meta, vcf, vep, annotsv -> tuple(meta, vcf, vep, annotsv, []) }
    }
    LUND_ENRICH(annotated, channel.value(enrichment_scripts),
                channel.value(resources.omim_morbid ?: []), channel.value(dbvar))
    scoring_input = LUND_ENRICH.out.vcf
    population_evidence = channel.empty()
    population_manifests = channel.empty()
    if (resources.population_sources) {
        ANNOTATE_POPULATION(scoring_input, resources.population_sources, ref[1], scripts.resolve('population/bin'))
        scoring_input = ANNOTATE_POPULATION.out.vcf
        population_evidence = ANNOTATE_POPULATION.out.evidence
        population_manifests = ANNOTATE_POPULATION.out.manifests
    }
    GENMOD_SCORE(scoring_input, channel.value(model))
    RANK_EXPORT(scoring_input.join(GENMOD_SCORE.out.vcf, failOnMismatch: true),
                channel.value(scripts.resolve('rank_export/bin/export_ranks.py')))

    rank_rows = RANK_EXPORT.out.ranks.map { meta, vcf, tbi, tsv ->
        [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex]
    }
    rank_details = RANK_EXPORT.out.ranks.map { meta, vcf, tbi, tsv -> tuple(meta.id, tbi, tsv) }

    publish:
    ranks = rank_rows
    details = rank_details
    breakends = ANNOTATION_PREPARE.out.breakends
    unannotated = LUND_ENRICH.out.unannotated
    annotsv = ANNOTSV.out.tsv
    population = population_evidence
    population_sources = population_manifests
}

output {
    ranks {
        path { row -> "samples/${row.label}/" }
        index {
            path 'samplesheet.csv'
            header true
        }
    }
    details {
        path { label, tbi, scores -> "samples/${label}/" }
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
    population {
        path { meta, tsv -> "samples/${meta.id}/" }
    }
    population_sources {
        path { manifest -> manifest >> "population_sources/${manifest.name}" }
    }
}

def annotationResources(value) {
    def config = inputPath(value, launchDir, '--resources')
    def resources = new JsonSlurper().parse(config.toFile())
    def directories = ['vep_cache', 'vep_plugins', 'annotsv_db']
    def required = directories + ['vep_synonyms', 'gnomad_sv']
    def dbvar = ['dbvar_del', 'dbvar_dup', 'dbvar_ins', 'dbvar_headers']
    def optional = dbvar + ['omim_morbid', 'artefact_vcf']
    if (!(resources instanceof Map) || !resources.keySet().every { it in (required + optional + 'population_sources') }) {
        error '--resources must be a JSON object with the keys documented in the annotation README'
    }
    if (dbvar.any { resources[it] } && !dbvar.every { resources[it] }) {
        error 'Provide all four dbVar resources together'
    }
    def paths = (required + optional.findAll { resources[it] }).collectEntries { key ->
        [(key): inputPath(resources[key], config.parent, key, key in directories)]
    }
    paths.gnomad_index = inputPath("${paths.gnomad_sv}.tbi", config.parent, 'gnomAD VCF index')
    paths.population_sources = populationInputs(resources.get('population_sources', []), config.parent)
    paths
}

def populationInputs(sources, base) {
    if (!(sources instanceof List)) {
        error 'population_sources must be a list of source objects'
    }
    def names = [] as Set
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
        def vcf = inputPath(source.vcf, base, "population VCF for ${id}")
        def settings = source.findAll { key, value -> key != 'vcf' } + [id: id]
        tuple(settings, vcf)
    }
}

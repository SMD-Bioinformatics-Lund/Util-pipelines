import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.file.Files

include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { SAMTOOLS_INDEX } from '../../modules/local/samtools_index/main'
include { SNIFFLES } from '../../modules/local/sniffles/main'
include { SAWFISH_DISCOVER } from '../../modules/local/sawfish_discover/main'
include { SAWFISH_JOINTCALL } from '../../modules/local/sawfish_jointcall/main'
include { MANTA } from '../../modules/local/manta/main'
include { TIDDIT_REFERENCE } from '../../modules/local/tiddit_reference/main'
include { TIDDIT } from '../../modules/local/tiddit/main'
include { GATK_GCNV } from '../../modules/local/gatk_gcnv/main'
include { SVDB_MERGE } from '../../modules/local/svdb_merge/main'
include { VCF_SORT_INDEX as SORT_CALLER_VCF; VCF_SORT_INDEX as SORT_MERGED_VCF } from '../../modules/local/vcf_sort_index/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()
    log.info paramsSummaryLog(workflow)

    def aliases = [hifi: 'hifi', lr: 'hifi', lrhmw: 'hifi', shortread: 'shortread', sr: 'shortread']
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'bam', null,
                              ['technology', 'type', 'platform']).collect { meta, bam ->
        def type = meta.remove('type')
        meta.technology = aliases[meta.technology ?: type?.toLowerCase(Locale.ROOT)] ?: params.technology
        tuple(meta, bam)
    }
    def technologies = rows.collect { meta, bam -> meta.technology }.toSet()
    def sr_models = rows.findAll { meta, bam -> meta.technology == 'shortread' }
        .collect { meta, bam -> [sex: meta.sex, platform: meta.platform ?: ''] }.unique()
    def olwgs_options = params.sr_platform || params.olwgs_ref_csv || params.olwgs_dict || params.olwgs_image
    def use_olwgs = olwgs_options || sr_models.any { it.platform }
    def selected = selectedCallers(use_olwgs)
    if (params.callers && selected.keySet() != technologies) {
        error "--callers must select callers for the technologies in this CSV (${technologies.join(', ')})"
    }
    def callers = selected.findAll { technology, sources -> technology in technologies }
    def hifi_callers = callers.hifi ?: []
    def shortread_callers = callers.shortread ?: []
    def run_sawfish = hifi_callers.contains('sawfish')
    def use_sawfish_cnv = run_sawfish && params.sawfish_cnv
    def run_tiddit = shortread_callers.contains('tiddit')
    def run_gatk = shortread_callers.contains('gatk')
    if (olwgs_options && !run_gatk) {
        error 'OLWGS options require short reads with the gatk caller'
    }
    def do_merge = params.merge && callers.values().any { it.size() > 1 }
    callers.each { technology, sources -> log.info "Callers (${technology}) ${sources.join(', ')}" }
    log.info "Cross-caller merge ${do_merge ? 'enabled' : 'disabled'}"
    if (run_sawfish) {
        log.info "Sawfish depth CNVs ${use_sawfish_cnv ? 'enabled' : 'disabled'}"
    }
    def ref = referenceFiles(params.fasta)
    def tiddit_index_files = []
    if (run_tiddit && params.tiddit_assembly && params.tiddit_bwa_index_dir) {
        def index_dir = launchDir.resolve(params.tiddit_bwa_index_dir.toString()).normalize()
        tiddit_index_files = ['amb', 'ann', 'bwt', 'pac', 'sa'].collect { suffix ->
            def index = index_dir.resolve("reference.fa.${suffix}")
            if (!Files.isRegularFile(index) || !Files.isReadable(index) || Files.size(index) == 0) {
                error "Missing, unreadable or empty BWA index file ${index}. " +
                      "Unset --tiddit_bwa_index_dir to build the index from the run FASTA."
            }
            index
        }
    }
    def excluded = use_sawfish_cnv ? inputPath(params.cnv_excluded_regions, launchDir, '--cnv_excluded_regions') : []
    def copy_numbers = rows.findAll { meta, bam -> use_sawfish_cnv && meta.technology == 'hifi' }
        .collectEntries { meta, bam -> [(meta.id): expectedCopyNumber(meta)] }
    def tandem = hifi_callers.contains('sniffles2') && params.tandem_repeats ?
                 inputPath(params.tandem_repeats, launchDir, '--tandem_repeats') : []
    def modules_dir = file("${projectDir}/../../modules/local")
    def olwgs = run_gatk && use_olwgs ? olwgsResources(sr_models) : null
    def gcnv = run_gatk ? gcnvResources(olwgs) : []
    def reports = ['caller-settings': callerSettings(callers)]
    if (olwgs) {
        reports['olwgs'] = olwgs
        log.info "OLWGS WGS ${olwgs.platform}/${olwgs.sex} using ${olwgs.model_shards.size()} model shards"
    }
    saveRunSettings(workflow, params, reports)

    def bam_by_label = rows.collectEntries { meta, bam -> [(meta.id): bam] }
    reference = channel.value(ref)
    SAMTOOLS_INDEX(channel.fromList(rows), channel.value(ref[1]))
    indexed = SAMTOOLS_INDEX.out.bai.map { meta, bai -> tuple(meta, bam_by_label[meta.id], bai) }
    hifi = indexed.filter { meta, bam, bai -> meta.technology == 'hifi' }
    shortread = indexed.filter { meta, bam, bai -> meta.technology == 'shortread' }

    raw_calls = channel.empty()
    gatk_segments = channel.empty()
    if (run_sawfish) {
        discovery_inputs = hifi.map { meta, bam, bai ->
            tuple(meta, bam, bai, copy_numbers.getOrDefault(meta.id, []))
        }
        SAWFISH_DISCOVER(discovery_inputs, reference, channel.value(excluded),
                         params.min_sv_size, params.sawfish_min_sv_mapq)
        joint_inputs = SAWFISH_DISCOVER.out.results.join(hifi, failOnMismatch: true)
        SAWFISH_JOINTCALL(joint_inputs, reference, params.sawfish_min_sv_mapq)
        raw_calls = raw_calls.mix(SAWFISH_JOINTCALL.out.vcf)
    }
    if (hifi_callers.contains('sniffles2')) {
        SNIFFLES(hifi, reference, channel.value(tandem), params.min_sv_size,
                 params.sniffles_min_support, params.sniffles_min_alignment_length, params.sniffles_min_mapq)
        raw_calls = raw_calls.mix(SNIFFLES.out.vcf)
    }
    if (shortread_callers.contains('manta')) {
        MANTA(shortread, reference, params.manta_min_scored_size,
              params.manta_min_spanning_count, params.manta_min_pass_quality)
        raw_calls = raw_calls.mix(MANTA.out.vcf)
    }
    if (run_tiddit) {
        log.info "TIDDIT local assembly ${params.tiddit_assembly ? 'enabled' : 'disabled'}"
        tiddit_indexes = channel.value(tiddit_index_files)
        if (params.tiddit_assembly && !tiddit_index_files) {
            log.info "TIDDIT will build one BWA index for all short-read BAMs from ${ref[0]}"
            TIDDIT_REFERENCE(channel.value(ref[0]))
            tiddit_indexes = TIDDIT_REFERENCE.out.indexes
        } else if (tiddit_index_files) {
            log.info "TIDDIT will reuse the BWA index in ${params.tiddit_bwa_index_dir}"
        }
        TIDDIT(shortread, reference, tiddit_indexes, params.tiddit_assembly, params.tiddit_min_sv_size,
               params.tiddit_min_mapq, params.tiddit_min_pairs, params.tiddit_min_split_reads)
        raw_calls = raw_calls.mix(TIDDIT.out.vcf)
    }
    if (run_gatk) {
        def gatk_dir = modules_dir.resolve('gatk_gcnv')
        def scripts = ['run_gcnv_case.py', 'prepare_gcnv_vcf.py', 'olwgs_case.py'].collect { gatk_dir.resolve("bin/${it}") }
        def image = olwgs ? olwgs.image : new JsonSlurper().parse(gatk_dir.resolve('containers.json').toFile())['4.6.2.0']
        GATK_GCNV(shortread, reference, channel.value(gcnv), channel.value(scripts),
                  params.gcnv_allosomal_contigs, params.gcnv_min_quality, use_olwgs, image)
        raw_calls = raw_calls.mix(GATK_GCNV.out.vcf)
        gatk_segments = GATK_GCNV.out.segments
    }
    SORT_CALLER_VCF(raw_calls)

    sorted = SORT_CALLER_VCF.out.vcf.branch { meta, source, vcf, tbi ->
        multiple: callers[meta.technology].size() > 1
        single: true
    }
    primary = sorted.single
    def settings = params.settings_label ? [settings: params.settings_label] : [:]
    callset_rows = sorted.multiple.map { meta, source, vcf, tbi ->
        [sample: meta.sample, label: meta.id, caller: source, vcf: vcf, tbi: tbi,
         sex: meta.sex, technology: meta.technology] + settings
    }
    if (do_merge) {
        grouped = sorted.multiple
            .map { meta, source, vcf, tbi -> tuple(groupKey(meta, callers[meta.technology].size()), vcf) }
            .groupTuple()
            .map { key, vcfs ->
                def meta = key.getGroupTarget()
                tuple(meta, callers[meta.technology], vcfs)
            }
        SVDB_MERGE(grouped, channel.value(modules_dir.resolve('svdb_merge/bin/merge_calls.py')))
        SORT_MERGED_VCF(SVDB_MERGE.out.vcf)
        primary = primary.mix(SORT_MERGED_VCF.out.vcf)
    }
    primary_rows = primary.map { meta, source, vcf, tbi ->
        [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex, technology: meta.technology] + settings
    }
    primary_indexes = primary.map { meta, source, vcf, tbi -> tuple(meta.id, tbi) }

    publish:
    calls = primary_rows
    indexes = primary_indexes
    caller_vcfs = callset_rows
    gcnv_segments = gatk_segments
}

output {
    calls {
        enabled (params.merge || selectedCallers().values().any { it.size() == 1 })
        path { row -> "vcf/${row.label}/" }
        index {
            path 'samplesheet.csv'
            header true
        }
    }
    indexes {
        path { label, tbi -> "vcf/${label}/" }
    }
    caller_vcfs {
        enabled (selectedCallers().values().any { it.size() > 1 })
        path { row -> "callers/${row.label}/" }
        index {
            path 'callsets.csv'
            header true
        }
    }
    gcnv_segments {
        path { meta, segments, audit ->
            segments >> "callers/${meta.id}/gatk/segments.vcf"
            audit >> "callers/${meta.id}/gatk/gcnv.audit.tsv"
        }
    }
}

def callerSettings(callers) {
    def shared = ['fasta', 'merge', 'min_sv_size', 'technology', 'tandem_repeats', 'sr_platform']
    def prefixes = ['cnv_', 'sawfish_', 'sniffles_', 'manta_', 'tiddit_', 'gcnv_', 'olwgs_']
    def options = params.findAll { name, value ->
        value != null && (name in shared || prefixes.any { name.startsWith(it) })
    }
    options.callers = callers.values().flatten().join(',')
    new TreeMap(options)
}

def selectedCallers(boolean use_olwgs = false) {
    def supported = [hifi: ['sawfish', 'sniffles2'], shortread: ['manta', 'tiddit', 'gatk']]
    if (!params.callers) {
        return [hifi: supported.hifi, shortread: use_olwgs ? supported.shortread : supported.shortread - 'gatk']
    }
    def requested = params.callers.split(',', -1)*.trim()
    def names = supported.values().flatten()
    if (!names.containsAll(requested) || requested.size() != requested.toSet().size()) {
        error "--callers requires a unique comma-separated list from ${names.join(',')}"
    }
    supported.collectEntries { technology, sources ->
        [(technology): requested.findAll { it in sources }]
    }.findAll { technology, sources -> sources }
}

def olwgsResources(rows) {
    // Use the depth driver's resolver before scheduling any tasks. Pass only platform and sex.
    def resolver = projectDir.resolve('../../bin/olwgs_gcnv.py').normalize()
    def python = System.getenv('UTIL_PIPELINES_PYTHON') ?: 'python3'
    def command = [python, '-B', resolver.toString(), '--rows', JsonOutput.toJson(rows)]
    for (name in ['sr_platform', 'olwgs_ref_csv', 'olwgs_dict', 'olwgs_image']) {
        if (params[name]) {
            command.add('--' + name.replace('_', '-'))
            command.add(params[name].toString())
        }
    }
    def lookup = new ProcessBuilder(command).directory(launchDir.toFile()).redirectErrorStream(true).start()
    def output = lookup.inputStream.text
    if (lookup.waitFor() != 0) {
        error output.trim()
    }
    new JsonSlurper().parseText(output)
}

def gcnvResources(olwgs) {
    if (olwgs) {
        return tuple(file(olwgs.intervals), file(olwgs.sequence_dictionary), file(olwgs.ploidy_model),
                     olwgs.model_shards.collect { file(it) })
    }
    def intervals = inputPath(params.gcnv_intervals, launchDir, '--gcnv_intervals')
    def dictionary = inputPath(params.gcnv_sequence_dictionary, launchDir, '--gcnv_sequence_dictionary')
    def ploidy = inputPath(params.gcnv_ploidy_model, launchDir, '--gcnv_ploidy_model', true)
    if (!params.gcnv_model_shards) {
        error 'Provide --gcnv_model_shards as a comma-separated list of extracted model directories'
    }
    def shards = params.gcnv_model_shards.split(',', -1).collect { path ->
        inputPath(path.trim(), launchDir, '--gcnv_model_shards', true)
    }
    if (!(params.gcnv_allosomal_contigs ==~ /(?:[A-Za-z0-9._-]+(?:,[A-Za-z0-9._-]+)*)?/)) {
        error '--gcnv_allosomal_contigs requires comma-separated reference contig names'
    }
    tuple(intervals, dictionary, ploidy, shards)
}

def expectedCopyNumber(meta) {
    if (meta.sex in ['2', 'F']) {
        return inputPath(params.cnv_expected_xx_cn, launchDir, '--cnv_expected_xx_cn')
    }
    if (meta.sex in ['1', 'M']) {
        return inputPath(params.cnv_expected_xy_cn, launchDir, '--cnv_expected_xy_cn')
    }
    error "Sawfish CNV discovery requires sex 1/M or 2/F for label '${meta.id}'"
}

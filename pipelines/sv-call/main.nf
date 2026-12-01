include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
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

    def supported = params.technology == 'hifi' ? ['sawfish', 'sniffles2'] : ['manta', 'tiddit', 'gatk']
    def callers = selectedCallers()
    if (callers.any { !(it in supported) } || callers.size() != callers.toSet().size()) {
        error "--callers requires a unique comma-separated list from ${supported.join(',')} for ${params.technology}"
    }
    def run_sawfish = callers.contains('sawfish')
    def use_sawfish_cnv = run_sawfish && params.sawfish_cnv
    def do_merge = params.merge && callers.size() > 1
    log.info """Technology         ${params.technology}
Callers            ${callers.join(', ')}
Cross-caller merge ${do_merge ? 'enabled' : 'disabled'}"""
    if (run_sawfish) {
        log.info "Sawfish depth CNVs ${use_sawfish_cnv ? 'enabled' : 'disabled'}"
    }
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'bam')
    def ref = referenceFiles(params.fasta)
    def excluded = use_sawfish_cnv ? inputPath(params.cnv_excluded_regions, launchDir, '--cnv_excluded_regions') : []
    def copy_numbers = rows.collectEntries { meta, bam ->
        [(meta.id): use_sawfish_cnv ? expectedCopyNumber(meta.sex) : []]
    }
    def tandem = callers.contains('sniffles2') && params.tandem_repeats ?
                 inputPath(params.tandem_repeats, launchDir, '--tandem_repeats') : []
    def gcnv = callers.contains('gatk') ? gcnvResources() : []
    def modules_dir = file("${projectDir}/../../modules/local")

    bams = channel.fromList(rows)
    reference = channel.value(ref)
    SAMTOOLS_INDEX(bams, channel.value(ref[1]))
    indexed = bams.join(SAMTOOLS_INDEX.out.bai, failOnMismatch: true)

    raw_calls = channel.empty()
    gatk_segments = channel.empty()
    if (run_sawfish) {
        discovery_inputs = indexed.map { meta, bam, bai -> tuple(meta, bam, bai, copy_numbers[meta.id]) }
        SAWFISH_DISCOVER(discovery_inputs, reference, channel.value(excluded), params.min_sv_size)
        joint_inputs = SAWFISH_DISCOVER.out.results.join(indexed, failOnMismatch: true)
        SAWFISH_JOINTCALL(joint_inputs, reference)
        raw_calls = raw_calls.mix(SAWFISH_JOINTCALL.out.vcf)
    }
    if (callers.contains('sniffles2')) {
        SNIFFLES(indexed, reference, channel.value(tandem), params.min_sv_size,
                 params.sniffles_min_support, params.sniffles_min_alignment_length)
        raw_calls = raw_calls.mix(SNIFFLES.out.vcf)
    }
    if (callers.contains('manta')) {
        MANTA(indexed, reference)
        raw_calls = raw_calls.mix(MANTA.out.vcf)
    }
    if (callers.contains('tiddit')) {
        TIDDIT_REFERENCE(channel.value(ref[0]))
        TIDDIT(indexed, reference, TIDDIT_REFERENCE.out.indexes)
        raw_calls = raw_calls.mix(TIDDIT.out.vcf)
    }
    if (callers.contains('gatk')) {
        def scripts = ['run_gcnv_case.py', 'prepare_gcnv_vcf.py'].collect { modules_dir.resolve("gatk_gcnv/bin/${it}") }
        GATK_GCNV(indexed, reference, channel.value(gcnv), channel.value(scripts),
                  params.gcnv_allosomal_contigs, params.gcnv_min_quality)
        raw_calls = raw_calls.mix(GATK_GCNV.out.vcf)
        gatk_segments = GATK_GCNV.out.segments
    }
    SORT_CALLER_VCF(raw_calls)

    primary = channel.empty()
    callset_rows = channel.empty()
    if (callers.size() > 1) {
        callset_rows = SORT_CALLER_VCF.out.vcf.map { meta, source, vcf, tbi ->
            [sample: meta.sample, label: meta.id, caller: source, vcf: vcf, tbi: tbi, sex: meta.sex]
        }
    } else {
        primary = SORT_CALLER_VCF.out.vcf
    }
    if (do_merge) {
        grouped = SORT_CALLER_VCF.out.vcf
            .map { meta, source, vcf, tbi -> tuple(meta, vcf) }
            .groupTuple(size: callers.size())
            .map { meta, vcfs -> tuple(meta, callers, vcfs) }
        SVDB_MERGE(grouped, channel.value(modules_dir.resolve('svdb_merge/bin/merge_calls.py')))
        SORT_MERGED_VCF(SVDB_MERGE.out.vcf)
        primary = SORT_MERGED_VCF.out.vcf
    }
    primary_rows = primary.map { meta, source, vcf, tbi ->
        [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex]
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
        enabled (params.merge || selectedCallers().size() == 1)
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
        enabled (selectedCallers().size() > 1)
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

def selectedCallers() {
    def defaults = params.technology == 'hifi' ? 'sawfish,sniffles2' : 'manta,tiddit'
    (params.callers ?: defaults).split(',', -1)*.trim()
}

def gcnvResources() {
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

def expectedCopyNumber(String sex) {
    if (sex in ['2', 'F']) {
        return inputPath(params.cnv_expected_xx_cn, launchDir, '--cnv_expected_xx_cn')
    }
    if (sex in ['1', 'M']) {
        return inputPath(params.cnv_expected_xy_cn, launchDir, '--cnv_expected_xy_cn')
    }
    error 'Sawfish CNV discovery requires sex 1/M or 2/F in each samplesheet row'
}

include { paramsHelp; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { SAMTOOLS_INDEX } from '../../modules/local/samtools_index/main'
include { SNIFFLES } from '../../modules/local/sniffles/main'
include { SAWFISH_DISCOVER } from '../../modules/local/sawfish_discover/main'
include { SAWFISH_JOINTCALL } from '../../modules/local/sawfish_jointcall/main'
include { SVDB_MERGE } from '../../modules/local/svdb_merge/main'
include { VCF_SORT_INDEX as SORT_CALLER_VCF; VCF_SORT_INDEX as SORT_MERGED_VCF } from '../../modules/local/vcf_sort_index/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()

    def callers = params.callers.split(',', -1)*.trim()
    if (callers.any { !(it in ['sawfish', 'sniffles2']) } || callers.size() != callers.toSet().size()) {
        error '--callers requires a unique comma-separated list from sawfish,sniffles2'
    }
    if (params.sawfish_cnv && !callers.contains('sawfish')) {
        error '--sawfish_cnv requires the sawfish caller'
    }
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'bam')
    def ref = referenceFiles(params.fasta)
    def excluded = params.sawfish_cnv ? inputPath(params.cnv_excluded_regions, launchDir, '--cnv_excluded_regions') : []
    def copy_numbers = rows.collectEntries { meta, bam ->
        [(meta.id): params.sawfish_cnv ? expectedCopyNumber(meta.sex) : []]
    }
    def tandem = params.tandem_repeats ? inputPath(params.tandem_repeats, launchDir, '--tandem_repeats') : []

    bams = channel.fromList(rows)
    reference = channel.value(ref)
    SAMTOOLS_INDEX(bams, channel.value(ref[1]))
    indexed = bams.join(SAMTOOLS_INDEX.out.bai, failOnMismatch: true)

    raw_calls = channel.empty()
    if (callers.contains('sawfish')) {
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
    SORT_CALLER_VCF(raw_calls)

    primary = SORT_CALLER_VCF.out.vcf
    per_caller = channel.empty()
    if (callers.size() > 1) {
        grouped = SORT_CALLER_VCF.out.vcf
            .map { meta, source, vcf, tbi -> tuple(meta, vcf) }
            .groupTuple(size: callers.size())
        SVDB_MERGE(grouped, channel.value(callers), channel.value(file("${projectDir}/../../modules/local/svdb_merge/bin/merge_calls.py")))
        SORT_MERGED_VCF(SVDB_MERGE.out.vcf)
        primary = SORT_MERGED_VCF.out.vcf
        per_caller = SORT_CALLER_VCF.out.vcf
    }
    primary_rows = primary.map { meta, source, vcf, tbi ->
        [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex]
    }
    primary_indexes = primary.map { meta, source, vcf, tbi -> tuple(meta.id, tbi) }

    publish:
    calls = primary_rows
    indexes = primary_indexes
    caller_vcfs = per_caller
}

output {
    calls {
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
        path { meta, source, vcf, tbi -> "callers/${meta.id}/" }
    }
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

include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { SVDB_MERGE } from '../../modules/local/svdb_merge/main'
include { TRUVARI_COLLAPSE } from '../../modules/local/truvari_collapse/main'
include { VCF_SORT_INDEX as SORT_INPUT_VCF; VCF_SORT_INDEX as SORT_MERGED_VCF } from '../../modules/local/vcf_sort_index/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()
    log.info paramsSummaryLog(workflow)
    saveRunSettings(workflow, params)

    def supported = ['sawfish', 'sniffles2', 'manta', 'tiddit', 'gatk']
    def priority = params.priority ? params.priority.split(',', -1)*.trim() : supported
    if (!supported.containsAll(priority) || priority.size() != priority.toSet().size()) {
        error '--priority requires a unique comma-separated list from sawfish,sniffles2,manta,tiddit,gatk'
    }
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'vcf', 'caller',
                               [], ['settings'])
    def group_id = { meta -> [meta.id, meta.settings ?: ''] }
    def groups = rows.groupBy { meta, vcf -> group_id(meta) }
    def has_settings = rows.any { meta, vcf -> meta.settings }
    def metadata = groups.collectEntries { key, entries ->
        def (id, settings) = key
        def label = settings ? "${id} (${settings})" : id
        def samples = entries.collect { it[0].sample }.toSet()
        def sexes = entries.collect { ['M': '1', 'F': '2'].get(it[0].sex, it[0].sex) }.toSet() - '0'
        if (samples.size() != 1 || sexes.size() > 1) {
            error "All rows for label '${label}' must describe the same sample"
        }
        def callers = entries.collect { it[0].caller }
        def hifi = callers.intersect(['sawfish', 'sniffles2'])
        if (callers.size() < 2 || (hifi && hifi.size() != callers.size())) {
            error "Label '${label}' requires two or more callers from one technology"
        }
        if (!priority.containsAll(callers)) {
            error "--priority does not include every caller for label '${label}'"
        }
        def meta = [id: id, sample: samples.first(), sex: sexes ? sexes.first() : '0',
                    technology: hifi ? 'hifi' : 'shortread',
                    callers: priority.findAll { it in callers }]
        if (settings) {
            meta.settings = settings
        }
        [(key): meta]
    }
    SORT_INPUT_VCF(channel.fromList(rows).map { meta, vcf -> tuple(metadata[group_id(meta)], meta.caller, vcf) })
    grouped = SORT_INPUT_VCF.out.vcf
        .map { meta, caller, vcf, tbi -> tuple(groupKey(meta, meta.callers.size()), vcf, tbi) }
        .groupTuple()
        .map { key, vcfs, indexes -> tuple(key.getGroupTarget(), key.getGroupTarget().callers, vcfs, indexes) }
    def merged = channel.empty()
    def collapsed = channel.empty()
    if (params.method in ['svdb', 'both']) {
        def merger = file("${projectDir}/../../modules/local/svdb_merge/bin/merge_calls.py")
        SVDB_MERGE(grouped.map { meta, callers, vcfs, indexes -> tuple(meta, callers, vcfs) }, channel.value(merger))
        merged = params.method == 'both' ?
            SVDB_MERGE.out.vcf.map { meta, caller, vcf -> tuple(meta, 'svdb', vcf) } : SVDB_MERGE.out.vcf
    }
    if (params.method in ['truvari', 'both']) {
        def reference = referenceFiles(params.fasta)
        def merger = file("${projectDir}/../../modules/local/truvari_collapse/bin/collapse_callers.py")
        TRUVARI_COLLAPSE(grouped, channel.value(reference), channel.value(merger))
        merged = merged.mix(TRUVARI_COLLAPSE.out.vcf)
        collapsed = TRUVARI_COLLAPSE.out.collapsed
    }
    SORT_MERGED_VCF(merged)
    merged_rows = SORT_MERGED_VCF.out.vcf.map { meta, caller, vcf, tbi ->
        def row = [sample: meta.sample, label: meta.id, vcf: vcf, sex: meta.sex, technology: meta.technology]
        if (has_settings) {
            row.settings = meta.settings ?: ''
        }
        params.method == 'svdb' ? row : row + [caller: caller]
    }
    merged_indexes = SORT_MERGED_VCF.out.vcf.map { meta, caller, vcf, tbi -> tuple(meta, tbi) }

    publish:
    calls = merged_rows
    indexes = merged_indexes
    collapsed_calls = collapsed
}

output {
    calls {
        path { row -> resultPath(row.label, row.settings) }
        index {
            path 'samplesheet.csv'
            header true
        }
    }
    indexes {
        path { meta, tbi -> resultPath(meta.id, meta.settings) }
    }
    collapsed_calls {
        enabled (params.method in ['truvari', 'both'])
        path { meta, vcf -> resultPath(meta.id, meta.settings) }
    }
}

def resultPath(label, settings) {
    def prefix = settings ? "settings/${settings}/" : ''
    "${prefix}vcf/${label}/"
}

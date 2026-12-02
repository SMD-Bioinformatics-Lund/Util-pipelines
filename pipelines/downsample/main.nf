include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { readSamplesheet } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { SAMTOOLS_INDEX } from '../../modules/local/samtools_index/main'
include { MOSDEPTH as MOSDEPTH_SOURCE; MOSDEPTH as MOSDEPTH_PANEL } from '../../modules/local/mosdepth/main'
include { SAMTOOLS_SUBSAMPLE } from '../../modules/local/samtools_subsample/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()
    log.info paramsSummaryLog(workflow)
    saveRunSettings(workflow, params)

    def fractions = decimalValues(params.fractions, '--fractions')
    def depths = decimalValues(params.depths, '--depths')
    def seeds = decimalValues(params.seeds, '--seeds')
    if ((!fractions && !depths) || fractions.any { it <= 0 || it >= 1 } || depths.any { it <= 0 }) {
        error 'Provide --fractions strictly between 0 and 1 and/or positive --depths'
    }
    if (!seeds || seeds.any { it < 0 || it > Integer.MAX_VALUE || it.scale() > 0 }) {
        error '--seeds requires nonnegative integers up to 2147483647'
    }
    def targets = fractions.collect { [mode: 'fraction', value: it] } + depths.collect { [mode: 'depth', value: it] }
    def settings = targets.collectMany { target -> seeds.collect { target + [seed: it.intValueExact()] } }
    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'bam')
    sources = channel.fromList(rows)
    SAMTOOLS_INDEX(sources, channel.value([]))
    MOSDEPTH_SOURCE(sources.join(SAMTOOLS_INDEX.out.bai, failOnMismatch: true))

    requests = sources.join(MOSDEPTH_SOURCE.out.summary, failOnMismatch: true).flatMap { meta, bam, summary ->
        def depth = meanDepth(summary)
        settings.collect { target ->
            if (target.mode == 'depth' && target.value >= depth) {
                error "Target ${target.value}x for ${meta.id} must be lower than its measured source depth (${depth}x)"
            }
            def fraction = target.mode == 'depth' ? target.value.divide(depth, 15, java.math.RoundingMode.HALF_UP) : target.value
            if (fraction <= 0 || fraction >= 1) {
                error "Sampling fraction for ${meta.id} rounds outside (0, 1)"
            }
            def value = target.value.toPlainString().replace('.', 'p')
            def id = "${meta.id}_${target.mode}-${value}_seed-${target.seed}".toString()
            if (id.size() > 255) {
                error "Derived label is too long for ${meta.id}. Shorten the input label or sampling value."
            }
            tuple(meta + [id: id], bam, target + [source: meta.id, source_depth: depth, fraction: fraction])
        }
    }
    SAMTOOLS_SUBSAMPLE(requests)
    MOSDEPTH_PANEL(SAMTOOLS_SUBSAMPLE.out.bam.map { meta, bam, bai, request -> tuple(meta, bam, bai) })

    panel = SAMTOOLS_SUBSAMPLE.out.bam.map { meta, bam, bai, request ->
        [sample: meta.sample, label: meta.id, bam: bam, sex: meta.sex]
    }
    indexes = SAMTOOLS_SUBSAMPLE.out.bam.map { meta, bam, bai, request -> tuple(meta.id, bai) }
    measurements = SAMTOOLS_SUBSAMPLE.out.bam.join(MOSDEPTH_PANEL.out.summary, failOnMismatch: true)
        .map { meta, bam, bai, request, summary ->
            [label: meta.id, source_label: request.source, source_depth: request.source_depth.toPlainString(),
             mode: request.mode, requested: request.value.toPlainString(), seed: request.seed,
             fraction: request.fraction.toPlainString(), achieved_depth: meanDepth(summary).toPlainString(), summary: summary]
        }

    publish:
    bams = panel
    bam_indexes = indexes
    coverage = measurements
    source_coverage = MOSDEPTH_SOURCE.out.summary
}

output {
    bams {
        path { row -> "bam/${row.label}/" }
        index {
            path 'samplesheet.csv'
            header true
        }
    }
    bam_indexes {
        path { label, bai -> "bam/${label}/" }
    }
    coverage {
        path { row -> "coverage/panel/${row.label}/" }
        index {
            path 'coverage.csv'
            header true
        }
    }
    source_coverage {
        path { meta, summary -> "coverage/source/${meta.id}/" }
    }
}

def decimalValues(value, String param) {
    if (!value.toString().trim()) {
        return []
    }
    value.toString().split(',', -1).collect { item ->
        def token = item.trim()
        if (!(token ==~ /[0-9]+(?:\.[0-9]+)?|\.[0-9]+/)) {
            error "${param} requires comma-separated decimal numbers"
        }
        new BigDecimal(token).stripTrailingZeros()
    }.unique()
}

def meanDepth(summary) {
    def total = summary.readLines().find { it.startsWith('total\t') }?.split('\t')
    if (!total || total[1].toBigDecimal() <= 0) {
        error 'mosdepth did not report a non-empty reference territory'
    }
    (total[2].toBigDecimal() / total[1].toBigDecimal()).stripTrailingZeros()
}

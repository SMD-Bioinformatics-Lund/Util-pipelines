include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { QUERY_IDS } from '../../modules/local/query_ids/main'
include { TRUVARI_BENCH } from '../../modules/local/truvari_bench/main'
include { TRUVARI_STRATIFY } from '../../modules/local/truvari_stratify/main'
include { BENCHMARK_REPORT } from '../../modules/local/benchmark_report/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()
    log.info paramsSummaryLog(workflow)
    saveRunSettings(workflow, params)

    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'vcf',
                               'caller', ['technology'], ['settings'])
    def reference = referenceFiles(params.fasta)
    def truth = inputPath(params.truth_vcf, launchDir, '--truth_vcf')
    def confident = inputPath(params.truth_bed, launchDir, '--truth_bed')
    def regions = params.regions ? inputPath(params.regions, launchDir, '--regions') : []
    def coverage = params.coverage_csv ? inputPath(params.coverage_csv, launchDir, '--coverage_csv') : null
    def tracks = params.giab_stratify ? giabTracks() : [:]
    def scripts = file("${projectDir}/../../modules/local")
    QUERY_IDS(channel.fromList(rows), channel.value(scripts.resolve('query_ids/bin/query_ids.py')))

    TRUVARI_BENCH(QUERY_IDS.out.vcf, channel.value(reference), channel.value(truth),
                  channel.value(confident), channel.value(regions),
                  channel.value(scripts.resolve('truvari_bench/bin/benchmark.py')), params.refine)

    def has_settings = rows.any { meta, vcf -> meta.settings }
    def metric_header = 'label\tsample\tstage\tTP-base\tTP-comp\tFP\tFN\tprecision\trecall\tf1\tcaller\ttechnology'
    metrics_table = TRUVARI_BENCH.out.metrics
        .map { meta, metrics ->
            def extra = [meta.caller ?: '', meta.technology ?: '']
            if (has_settings) {
                extra << (meta.settings ?: '')
            }
            metrics.readLines().collect { row -> "${row}\t${extra.join('\t')}\n" }.join()
        }
        .collectFile(name: 'metrics.tsv', sort: true,
                     seed: metric_header + (has_settings ? '\tsettings\n' : '\n'))

    stratify_inputs = TRUVARI_BENCH.out.results
        .map { meta, benchmark, assessment, bed -> tuple(meta, benchmark) }
        .collect(flat: false, sort: { row -> "${row[0].id}\t${row[0].caller ?: ''}\t${row[0].settings ?: ''}".toString() })
        .map { entries ->
            def (metadata, benchmarks) = entries.transpose()
            tuple(metadata, benchmarks)
        }
    def stratify_script = file("${projectDir}/../../modules/local/truvari_stratify/bin/stratify.py")
    TRUVARI_STRATIFY(stratify_inputs, channel.value(tuple(tracks.keySet().toList(), tracks.values().toList())),
                    channel.value(reference[1]), channel.value(stratify_script))

    depth_report = channel.empty()
    benchmark_plots = channel.empty()
    if (params.plots || coverage) {
        def report_script = file("${projectDir}/../../modules/local/benchmark_report/bin/report.R")
        BENCHMARK_REPORT(metrics_table, channel.value(coverage ?: []), channel.value(report_script), params.plots)
        depth_report = BENCHMARK_REPORT.out.depth
        benchmark_plots = BENCHMARK_REPORT.out.plots
    }

    publish:
    benchmarks = TRUVARI_BENCH.out.results
    query_ids = QUERY_IDS.out.identity
    metrics = metrics_table
    metrics_by_type_size = TRUVARI_STRATIFY.out.metrics
    metrics_by_giab_stratum = TRUVARI_STRATIFY.out.giab
    depth_vs_f1 = depth_report
    plots = benchmark_plots
}

output {
    benchmarks {
        path { meta, benchmark, assessment, bed -> benchmarkDirectory(meta) }
    }
    query_ids {
        path { meta, mapping, identity -> benchmarkDirectory(meta) }
    }
    metrics {}
    metrics_by_type_size {}
    metrics_by_giab_stratum {
        enabled (params.giab_stratify)
    }
    depth_vs_f1 {
        enabled (params.coverage_csv != null)
    }
    plots {
        enabled (params.plots)
    }
}

def benchmarkDirectory(meta) {
    def prefix = meta.settings ? "settings/${meta.settings}/" : ''
    prefix + (meta.caller ? "callsets/${meta.caller}/${meta.id}/" : "samples/${meta.id}/")
}

def giabTracks() {
    if (!params.giab_strata) {
        def directory = inputPath(params.giab_strata_dir, launchDir, '--giab_strata_dir', true)
        return [
            repeat: inputPath('GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz', directory, 'GIAB repeat BED'),
            segdup: inputPath('GRCh38_segdups.bed.gz', directory, 'GIAB segmental duplication BED')
        ]
    }

    def sheet = inputPath(params.giab_strata, launchDir, '--giab_strata')
    def rows = sheet.splitCsv(quote: '"', strip: true)
    if (rows.size() < 2) {
        error '--giab_strata needs a stratum,bed header and at least one track'
    }
    def columns = rows[0]
    columns[0] = columns[0].replaceFirst(/^\uFEFF/, '')
    if (!columns.containsAll(['stratum', 'bed']) || columns.size() != columns.toSet().size()) {
        error '--giab_strata needs unique CSV headers including stratum and bed'
    }
    def tracks = [:]
    rows.drop(1).withIndex(2).each { values, line ->
        def row = [columns, values].transpose().collectEntries()
        if (!(row.stratum ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) || tracks.containsKey(row.stratum)) {
            error "Use a unique stratum name on --giab_strata row ${line}"
        }
        tracks[row.stratum] = inputPath(row.bed, sheet.parent, "BED for GIAB stratum '${row.stratum}'")
    }
    tracks
}

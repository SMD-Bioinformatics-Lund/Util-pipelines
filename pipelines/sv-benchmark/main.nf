include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { saveRunSettings } from '../../subworkflows/local/run_settings'
include { TRUVARI_BENCH } from '../../modules/local/truvari_bench/main'
include { TRUVARI_STRATIFY } from '../../modules/local/truvari_stratify/main'
include { DEPTH_F1_REPORT } from '../../modules/local/depth_f1_report/main'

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
                               'caller', ['technology'])
    def reference = referenceFiles(params.fasta)
    def truth = inputPath(params.truth_vcf, launchDir, '--truth_vcf')
    def confident = inputPath(params.truth_bed, launchDir, '--truth_bed')
    def regions = params.regions ? inputPath(params.regions, launchDir, '--regions') : []
    def coverage = params.coverage_csv ? inputPath(params.coverage_csv, launchDir, '--coverage_csv') : null
    def script = file("${projectDir}/../../modules/local/truvari_bench/bin/benchmark.py")

    TRUVARI_BENCH(channel.fromList(rows), channel.value(reference), channel.value(truth),
                  channel.value(confident), channel.value(regions), channel.value(script), params.refine)

    metrics_table = TRUVARI_BENCH.out.metrics
        .map { meta, metrics ->
            def caller = meta.caller ?: ''
            def technology = meta.technology ?: ''
            metrics.readLines().collect { row -> "${row}\t${caller}\t${technology}\n" }.join()
        }
        .collectFile(name: 'metrics.tsv', sort: true,
                     seed: 'label\tsample\tstage\tTP-base\tTP-comp\tFP\tFN\tprecision\trecall\tf1\tcaller\ttechnology\n')

    stratify_inputs = TRUVARI_BENCH.out.results
        .map { meta, benchmark, assessment, bed -> tuple(meta, benchmark) }
        .collect(flat: false, sort: { row -> "${row[0].id}\t${row[0].caller ?: ''}".toString() })
        .map { entries ->
            def (metadata, benchmarks) = entries.transpose()
            tuple(metadata, benchmarks)
        }
    def stratify_script = file("${projectDir}/../../modules/local/truvari_stratify/bin/stratify.py")
    TRUVARI_STRATIFY(stratify_inputs, channel.value(stratify_script))

    depth_report = channel.empty()
    if (coverage) {
        def report_script = file("${projectDir}/../../modules/local/depth_f1_report/bin/depth_f1.R")
        DEPTH_F1_REPORT(metrics_table, channel.value(coverage), channel.value(report_script))
        depth_report = DEPTH_F1_REPORT.out.report
    }

    publish:
    benchmarks = TRUVARI_BENCH.out.results
    metrics = metrics_table
    metrics_by_type_size = TRUVARI_STRATIFY.out.metrics
    depth_vs_f1 = depth_report
}

output {
    benchmarks {
        path { meta, benchmark, assessment, bed ->
            meta.caller ? "callsets/${meta.caller}/${meta.id}/" : "samples/${meta.id}/"
        }
    }
    metrics {}
    metrics_by_type_size {}
    depth_vs_f1 {}
}

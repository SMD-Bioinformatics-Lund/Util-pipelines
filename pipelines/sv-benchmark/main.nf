include { paramsHelp; validateParameters } from 'plugin/nf-schema'
include { inputPath; readSamplesheet; referenceFiles } from '../../subworkflows/local/inputs'
include { TRUVARI_BENCH } from '../../modules/local/truvari_bench/main'

workflow {
    main:
    if (params.help) {
        log.info paramsHelp()
        exit 0
    }
    validateParameters()

    def rows = readSamplesheet(params.input, file("${projectDir}/assets/schema_input.json"), 'vcf')
    def reference = referenceFiles(params.fasta)
    def truth = inputPath(params.truth_vcf, launchDir, '--truth_vcf')
    def confident = inputPath(params.truth_bed, launchDir, '--truth_bed')
    def regions = params.regions ? inputPath(params.regions, launchDir, '--regions') : []
    def script = file("${projectDir}/../../modules/local/truvari_bench/bin/benchmark.py")

    TRUVARI_BENCH(channel.fromList(rows), channel.value(reference), channel.value(truth),
                  channel.value(confident), channel.value(regions), channel.value(script), params.refine)

    metrics_table = TRUVARI_BENCH.out.metrics
        .map { it.text }
        .collectFile(name: 'metrics.tsv', sort: true, seed: 'label\tsample\tstage\tTP-base\tTP-comp\tFP\tFN\tprecision\trecall\tf1\n')

    publish:
    benchmarks = TRUVARI_BENCH.out.results
    metrics = metrics_table
}

output {
    benchmarks {
        path { meta, benchmark, assessment, bed -> "samples/${meta.id}/" }
    }
    metrics {}
}

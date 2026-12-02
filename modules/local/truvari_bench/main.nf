process TRUVARI_BENCH {
    tag { [meta.id, meta.caller, meta.settings].findAll().join(':') }
    label 'process_medium'

    conda 'bioconda::truvari=5.5.0=pyhdfd78af_1'
    container 'quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1'

    input:
    tuple val(meta), path('query.vcf')
    tuple path('reference.fa'), path('reference.fa.fai')
    path 'truth.vcf'
    path(confident, stageAs: 'confident/*')
    path(regions, stageAs: 'regions/*')
    path 'benchmark.py'
    val refine

    output:
    tuple val(meta), path('benchmark'), path('assessment.json'), path('effective.bed'), emit: results
    tuple val(meta), path('metrics.rows.tsv'), emit: metrics

    script:
    def refine_flag = refine ? '--refine' : ''
    def region_flag = regions ? '--regions regions/*' : ''
    """
    python benchmark.py --label '${meta.id}' --sample '${meta.sample}' \\
        --confident confident/* --threads ${task.cpus} ${region_flag} ${refine_flag}
    """
}

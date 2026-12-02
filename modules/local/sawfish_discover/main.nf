process SAWFISH_DISCOVER {
    tag { meta.id }
    label 'process_high'

    conda 'bioconda::sawfish=2.3.1'
    container 'quay.io/biocontainers/sawfish:2.3.1--h9ee0642_0'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai'), path(expected_cn, stageAs: 'expected_cn/*')
    tuple path('reference.fa'), path('reference.fa.fai')
    path(excluded, stageAs: 'excluded/*')
    val min_sv_size
    val min_mapq

    output:
    tuple val(meta), path('discovery'), emit: results

    script:
    def cnv = expected_cn ? '--expected-cn expected_cn/* --cnv-excluded-regions excluded/*' : '--disable-cnv'
    """
    sawfish discover --ref reference.fa --bam reads.bam --disable-path-canonicalization \\
        --threads ${task.cpus} --min-indel-size ${min_sv_size} --min-sv-mapq ${min_mapq} --output-dir discovery ${cnv}
    """
}

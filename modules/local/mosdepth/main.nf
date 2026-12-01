process MOSDEPTH {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::mosdepth=0.3.11'
    container 'quay.io/biocontainers/mosdepth:0.3.11--h0ec343a_1'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')

    output:
    tuple val(meta), path('coverage.mosdepth.summary.txt'), emit: summary

    script:
    """
    mosdepth --no-per-base --threads ${task.cpus - 1} coverage reads.bam
    """
}

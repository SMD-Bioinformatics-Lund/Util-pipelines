process TIDDIT {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::tiddit=3.9.7'
    container 'quay.io/biocontainers/tiddit:3.9.7--py312hfcd9dac_0'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    path bwa_indexes

    output:
    tuple val(meta), val('tiddit'), path('tiddit.vcf'), emit: vcf

    script:
    """
    tiddit --sv --bam reads.bam --ref reference.fa --threads ${task.cpus} -o tiddit
    """
}

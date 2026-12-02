process SAWFISH_JOINTCALL {
    tag { meta.id }
    label 'process_high'

    conda 'bioconda::sawfish=2.3.1'
    container 'quay.io/biocontainers/sawfish:2.3.1--h9ee0642_0'

    input:
    tuple val(meta), path('discovery'), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    val min_mapq

    output:
    tuple val(meta), val('sawfish'), path('sawfish.vcf.gz'), emit: vcf

    script:
    // Both Sawfish tasks stage the same relative BAM and fresh index names.
    """
    sawfish joint-call --ref reference.fa --threads ${task.cpus} --min-sv-mapq ${min_mapq} \\
        --sample discovery --output-dir joint
    mv joint/genotyped.sv.vcf.gz sawfish.vcf.gz
    """
}

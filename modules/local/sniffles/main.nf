process SNIFFLES {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::sniffles=2.8.0'
    container 'quay.io/biocontainers/sniffles:2.8.0--pyhdfd78af_1'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    path(tandem, stageAs: 'repeats/*')
    val min_sv_size
    val min_support
    val min_alignment_length
    val min_mapq

    output:
    tuple val(meta), val('sniffles2'), path('sniffles2.vcf'), emit: vcf

    script:
    def repeats = tandem ? '--tandem-repeats repeats/*' : ''
    """
    sniffles --input reads.bam --reference reference.fa --vcf sniffles2.vcf \\
        --sample-id '${meta.sample}' --threads ${task.cpus} --minsvlen ${min_sv_size} \\
        --minsupport ${min_support} --min-alignment-length ${min_alignment_length} --mapq ${min_mapq} ${repeats}
    """
}

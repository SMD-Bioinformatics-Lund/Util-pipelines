process SAMTOOLS_SUBSAMPLE {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::samtools=1.22.1'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0'

    input:
    tuple val(meta), path('input.bam'), val(request)

    output:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai'), val(request), emit: bam

    script:
    """
    samtools view -@ ${task.cpus - 1} --subsample-seed ${request.seed} \
        --subsample ${request.fraction.toPlainString()} -b -o reads.bam input.bam
    samtools index -@ ${task.cpus - 1} reads.bam
    """
}

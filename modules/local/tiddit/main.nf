process TIDDIT {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::tiddit=3.9.7'
    container 'quay.io/biocontainers/tiddit:3.9.7--py312hfcd9dac_0'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    path bwa_indexes
    val assembly
    val min_sv_size
    val min_mapq
    val min_pairs
    val min_split_reads

    output:
    tuple val(meta), val('tiddit'), path('tiddit.vcf'), emit: vcf

    script:
    def assembly_flag = assembly ? '' : ' --skip_assembly'
    """
    tiddit --sv --bam reads.bam --ref reference.fa --threads ${task.cpus} \\
        -z ${min_sv_size} -q ${min_mapq} -p ${min_pairs} -r ${min_split_reads} -o tiddit${assembly_flag}
    """
}

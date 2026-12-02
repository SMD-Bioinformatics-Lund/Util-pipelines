process ANNOTATION_PREPARE {
    tag { meta.id }

    conda 'bioconda::pysam=0.24.1'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('input.vcf')
    path 'reference.fa.fai'
    path 'prepare.py'
    val requirements

    output:
    tuple val(meta), path('variants.vcf'), emit: variants
    tuple val(meta), path('breakends.vcf.gz'), path('breakends.vcf.gz.tbi'), emit: breakends

    script:
    def extra = [requirements.pli ? '--refresh-pli' : '',
                 requirements.inheritance ? '--refresh-inheritance' : ''].join(' ')
    """
    python prepare.py --sample '${meta.sample}' ${extra}
    """
}

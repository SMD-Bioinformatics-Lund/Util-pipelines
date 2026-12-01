process ANNOTATION_PREPARE {
    tag { meta.id }

    conda 'bioconda::pysam=0.24.1'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('input.vcf')
    path 'reference.fa.fai'
    path 'prepare.py'

    output:
    tuple val(meta), path('variants.vcf'), emit: variants
    tuple val(meta), path('breakends.vcf.gz'), path('breakends.vcf.gz.tbi'), emit: breakends

    script:
    """
    python prepare.py --sample '${meta.sample}'
    """
}

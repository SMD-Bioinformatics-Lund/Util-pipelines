process ANNOTATED_VCF {
    tag { meta.id }

    conda 'bioconda::pysam=0.24.1'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('annotations.vcf')

    output:
    tuple val(meta), path('annotated.vcf.gz'), path('annotated.vcf.gz.tbi'), emit: vcf

    script:
    """
    python -c "import pysam; pysam.tabix_compress('annotations.vcf', 'annotated.vcf.gz'); pysam.tabix_index('annotated.vcf.gz', preset='vcf')"
    """
}

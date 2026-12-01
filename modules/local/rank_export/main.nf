process RANK_EXPORT {
    tag { meta.id }

    conda 'bioconda::pysam=0.24.1'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('annotations.vcf'), path('scored.vcf')
    path 'export_ranks.py'

    output:
    tuple val(meta), path('ranked.vcf.gz'), path('ranked.vcf.gz.tbi'), path('ranked.tsv'), emit: ranks

    script:
    """
    python export_ranks.py --sample '${meta.sample}'
    """
}

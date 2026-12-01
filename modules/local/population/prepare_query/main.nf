process POPULATION_PREPARE_QUERY {
    tag { meta.id }

    conda 'bioconda::pysam=0.24.1 conda-forge::python=3.12'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('annotations.vcf')
    path 'population.py'

    output:
    tuple val(meta), path('query.vcf'), emit: query

    script:
    """
    python population.py prepare-query
    """
}

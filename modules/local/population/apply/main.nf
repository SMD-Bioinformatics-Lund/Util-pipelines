process POPULATION_APPLY {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::pysam=0.24.1 conda-forge::python=3.12'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('annotations.vcf'), path(matches, stageAs: 'matches/*')
    path(sources, stageAs: 'sources/*')
    path 'population.py'

    output:
    tuple val(meta), path('population.vcf'), emit: vcf
    tuple val(meta), path('population.tsv'), emit: evidence

    script:
    """
    python population.py apply
    """
}

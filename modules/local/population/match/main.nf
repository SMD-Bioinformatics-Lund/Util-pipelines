process POPULATION_MATCH {
    tag { "${meta.id}:${source_id}" }
    label 'process_medium'

    conda 'bioconda::svdb=2.12.0'
    container 'quay.io/biocontainers/svdb:2.12.0--py312hfcd9dac_0'

    input:
    tuple val(meta), path('query.vcf'), val(source_id), path('source')
    path 'match.py'

    output:
    tuple val(meta), path("${source_id}.matches.vcf"), emit: matches

    script:
    """
    python match.py '${source_id}'
    """
}

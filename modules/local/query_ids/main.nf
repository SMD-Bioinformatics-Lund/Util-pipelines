process QUERY_IDS {
    tag { [meta.id, meta.caller, meta.settings].findAll().join(':') }

    conda 'conda-forge::python=3.12'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('input.vcf')
    path 'query_ids.py'

    output:
    tuple val(meta), path('query.ids.vcf'), emit: vcf
    tuple val(meta), path('query_ids.tsv'), path('query_identity.json'), emit: identity

    script:
    """
    python query_ids.py input.vcf
    """
}

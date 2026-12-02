process SVDB_MERGE {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::svdb=2.12.2'
    container 'quay.io/biocontainers/svdb:2.12.2--py312hfcd9dac_0'

    input:
    tuple val(meta), val(callers), path(vcfs)
    path 'merge_calls.py'

    output:
    tuple val(meta), val('merged'), path('merged.vcf'), emit: vcf

    script:
    """
    python merge_calls.py ${callers.join(' ')}
    """
}

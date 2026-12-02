process TRUVARI_COLLAPSE {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::truvari=5.5.0=pyhdfd78af_1'
    container 'quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1'

    input:
    tuple val(meta), val(callers), path(vcfs), path(indexes)
    tuple path('reference.fa'), path('reference.fa.fai')
    path 'collapse_callers.py'

    output:
    tuple val(meta), val('truvari'), path('truvari.vcf'), emit: vcf
    tuple val(meta), path('collapsed.vcf'), emit: collapsed

    script:
    """
    python collapse_callers.py --sample '${meta.sample}' ${callers.join(' ')}
    """
}

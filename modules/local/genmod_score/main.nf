process GENMOD_SCORE {
    tag { "${meta.id} (${meta.model})" }

    conda 'bioconda::genmod=3.9 conda-forge::setuptools=75.3.0'
    container 'quay.io/biocontainers/genmod:3.9--pyhdfd78af_0'

    input:
    tuple val(meta), path('annotations.vcf'), path('rank_model.ini')

    output:
    tuple val(meta), path('scored.vcf'), emit: vcf

    script:
    """
    genmod score --family_id '${meta.sample}' --score_config rank_model.ini \\
        --rank_results --outfile scored.vcf annotations.vcf
    """
}

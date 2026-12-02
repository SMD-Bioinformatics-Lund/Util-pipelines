process GENMOD_MODELS {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::genmod=3.9 conda-forge::setuptools=75.3.0'
    container 'quay.io/biocontainers/genmod:3.9--pyhdfd78af_0'

    input:
    tuple val(meta), path('annotations.vcf')
    path 'reduced_penetrance.tsv'
    path 'model_evidence.py'

    output:
    tuple val(meta), path('modeled.vcf'), emit: vcf

    script:
    def sex = [M: '1', F: '2'].get(meta.sex, meta.sex)
    """
    python model_evidence.py --sample '${meta.sample}' --sex '${sex}' --processes ${task.cpus}
    """
}

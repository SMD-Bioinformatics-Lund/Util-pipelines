import groovy.json.JsonOutput

process RANK_MODEL {
    tag { model.label }

    conda 'bioconda::genmod=3.9 conda-forge::setuptools=75.3.0'
    container 'quay.io/biocontainers/genmod:3.9--pyhdfd78af_0'

    input:
    tuple val(model), path('source.ini')
    val resources
    path 'prepare_model.py'

    output:
    tuple val(model.label), path('rank_model.ini'), path('model.json'), emit: model

    script:
    def settings = JsonOutput.toJson([model: model, resources: resources])
    """
    cat > settings.json <<'MODEL_CONFIG'
    ${settings}
    MODEL_CONFIG
    python prepare_model.py
    """
}

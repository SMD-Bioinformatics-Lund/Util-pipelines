import groovy.json.JsonOutput

process POPULATION_PREPARE_SOURCE {
    tag { source.id }
    label 'process_medium'

    conda 'bioconda::pysam=0.24.1 conda-forge::python=3.12'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(source), path('snapshot.vcf')
    path 'reference.fa.fai'
    path 'population.py'
    path 'contig_aliases.py'

    output:
    tuple val(source.id), path("${source.id}"), emit: bundle
    path "${source.id}/${source.id}.json", emit: manifest

    script:
    """
    cat > source.json <<'POPULATION_CONFIG'
    ${JsonOutput.toJson(source)}
    POPULATION_CONFIG
    python population.py prepare-source --config source.json
    """
}

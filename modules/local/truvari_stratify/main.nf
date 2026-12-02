import groovy.json.JsonOutput

process TRUVARI_STRATIFY {
    conda 'bioconda::truvari=5.5.0=pyhdfd78af_1'
    container 'quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1'

    input:
    tuple val(callsets), path(benchmarks, stageAs: 'inputs/???/*', arity: '1..*')
    path 'stratify.py'

    output:
    path 'metrics_by_type_size.tsv', emit: metrics

    script:
    def manifest = [callsets, benchmarks].transpose().collect { meta, directory ->
        [label: meta.id, sample: meta.sample, caller: meta.caller ?: '',
         technology: meta.technology ?: '', benchmark: directory.toString()]
    }
    """
    cat > callsets.json <<'EOF'
    ${JsonOutput.toJson(manifest)}
    EOF
    python stratify.py callsets.json > metrics_by_type_size.tsv
    """
}

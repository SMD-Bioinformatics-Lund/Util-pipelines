import groovy.json.JsonOutput

process TRUVARI_STRATIFY {
    conda 'bioconda::truvari=5.5.0=pyhdfd78af_1'
    container 'quay.io/biocontainers/truvari:5.5.0--pyhdfd78af_1'

    input:
    tuple val(callsets), path(benchmarks, stageAs: 'inputs/???/*', arity: '1..*')
    tuple val(track_names), path(beds, stageAs: 'beds/???/*', arity: '0..*')
    path 'reference.fa.fai'
    path 'stratify.py'

    output:
    path 'metrics_by_type_size.tsv', emit: metrics
    path 'metrics_by_giab_stratum.tsv', optional: true, emit: giab

    script:
    def manifest = [callsets, benchmarks].transpose().collect { meta, directory ->
        [label: meta.id, sample: meta.sample, caller: meta.caller ?: '',
         technology: meta.technology ?: '', benchmark: directory.toString()] +
            (meta.settings ? [settings: meta.settings] : [:])
    }
    def tracks = [track_names, beds].transpose().collect { name, bed -> [stratum: name, bed: bed.toString()] }
    def track_args = tracks ? '--giab-strata strata.json --fai reference.fa.fai' : ''
    """
    cat > callsets.json <<'EOF'
    ${JsonOutput.toJson(manifest)}
    EOF
    cat > strata.json <<'EOF'
    ${JsonOutput.toJson(tracks)}
    EOF
    python stratify.py callsets.json ${track_args} > metrics_by_type_size.tsv
    """
}

def gatkCommand(task, olwgs, heap_gib, command) {
    def heap_mb = Math.min((task.memory.toMega() * 0.7).intValue(), heap_gib * 1024)
    def activate = olwgs ? '''
    set +u
    source activate gatk
    export HOME="$PWD"
    ''' : ''
    """
    export XDG_CACHE_HOME="\$PWD/.cache"
    export MPLCONFIGDIR="\$PWD/.cache/matplotlib"
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export THEANO_FLAGS="base_compiledir=\$PWD/.theano"
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}
    ${activate}
    python -B -m run_gcnv_case --java-memory-mb ${heap_mb} ${command}
    """
}

process GATK_GCNV_COUNTS {
    tag { meta.id }
    label 'process_high'
    conda 'bioconda::gatk4=4.6.2.0 bioconda::gcnvkernel=0.9'
    container { image }

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    tuple path('model.interval_list'), path('model.dict')
    path 'run_gcnv_case.py'
    path 'olwgs_case.py'
    val allosomes
    val olwgs
    val image

    output:
    tuple val(meta), path('counts.tsv'), emit: counts
    tuple val(meta), path('contigs.json'), emit: contigs

    script:
    gatkCommand(task, olwgs, 20, olwgs ? 'counts --olwgs' : "counts --allosomal-contigs '${allosomes}'")
}

process GATK_GCNV_PLOIDY {
    tag { meta.id }
    label 'process_high'
    conda 'bioconda::gatk4=4.6.2.0 bioconda::gcnvkernel=0.9'
    container { image }

    input:
    tuple val(meta), path('counts.tsv')
    path 'ploidy-model'
    path(shards, stageAs: 'models/shard????', arity: '1..*')
    path 'run_gcnv_case.py'
    val olwgs
    val image

    output:
    tuple val(meta), path('gcnv_case/ploidy-calls'), emit: calls

    script:
    gatkCommand(task, olwgs, 20, 'ploidy')
}

process GATK_GCNV_SHARD {
    tag { "${meta.id}:shard${index + 1}" }
    label 'process_high'
    conda 'bioconda::gatk4=4.6.2.0 bioconda::gcnvkernel=0.9'
    container { image }

    input:
    tuple val(meta), path('counts.tsv'), path('ploidy-calls'), val(index), path('model')
    path 'run_gcnv_case.py'
    val olwgs
    val image

    output:
    tuple val(meta), val(index), path('gcnv_case/shard-calls'), emit: calls

    script:
    gatkCommand(task, olwgs, 25, 'shard')
}

process GATK_GCNV_POSTPROCESS {
    tag { meta.id }
    label 'process_high'
    conda 'bioconda::gatk4=4.6.2.0 bioconda::gcnvkernel=0.9'
    container { image }

    input:
    tuple val(meta), path(calls, stageAs: 'calls/shard????', arity: '1..*'), path('ploidy-calls'), path('contigs.json')
    path 'model.dict'
    path(shards, stageAs: 'models/shard????', arity: '1..*')
    path 'run_gcnv_case.py'
    path 'olwgs_case.py'
    path 'prepare_gcnv_vcf.py'
    val min_quality
    val olwgs
    val image

    output:
    tuple val(meta), val('gatk'), path('gatk.vcf'), emit: vcf
    tuple val(meta), path('gcnv_case/segments.vcf'), path('gcnv.audit.tsv'), emit: segments

    script:
    gatkCommand(task, olwgs, 25, "postprocess --sample '${meta.sample}' --min-quality ${min_quality}")
}

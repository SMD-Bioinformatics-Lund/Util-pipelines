process GATK_GCNV {
    tag { meta.id }
    label 'process_high'

    conda 'bioconda::gatk4=4.6.2.0 bioconda::gcnvkernel=0.9'
    container { image }

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    tuple path('model.interval_list'), path('model.dict'), path('ploidy-model'),
          path(shards, stageAs: 'models/shard????', arity: '1..*')
    tuple path('run_gcnv_case.py'), path('prepare_gcnv_vcf.py'), path('olwgs_case.py')
    val allosomes
    val min_quality
    val olwgs
    val image

    output:
    tuple val(meta), val('gatk'), path('gatk.vcf'), emit: vcf
    tuple val(meta), path('gcnv_case/segments.vcf'), path('gcnv.audit.tsv'), emit: segments

    script:
    def java_memory = Math.min((task.memory.toMega() * 0.7).intValue(), 25 * 1024)
    def count_memory = Math.min(java_memory, 20 * 1024)
    def commands = olwgs ? """
    set +u
    source activate gatk
    export HOME="\$PWD"
    python -B -m olwgs_case --sample '${meta.sample}' --min-quality ${min_quality} \\
        --java-memory-mb ${java_memory} --ploidy-java-memory-mb ${count_memory}
    """ : """
    ln -s model.dict reference.dict
    gatk --java-options '-Xmx${count_memory}m -XX:-UsePerfData' CollectReadCounts \\
        -I reads.bam -R reference.fa -L model.interval_list \\
        --interval-merging-rule OVERLAPPING_ONLY --format TSV -O counts.tsv
    python run_gcnv_case.py --counts counts.tsv --ploidy-model ploidy-model \\
        --model-shards models/* --sequence-dictionary reference.dict \\
        --output gcnv_case --allosomal-contigs '${allosomes}' \\
        --ploidy-java-memory-mb ${count_memory} --java-memory-mb ${java_memory}
    python prepare_gcnv_vcf.py --input gcnv_case/segments.vcf --output gatk.vcf \\
        --sample-name '${meta.sample}' --audit gcnv.audit.tsv --min-quality ${min_quality} \\
        --ploidy-calls gcnv_case/ploidy-calls/SAMPLE_0/contig_ploidy.tsv --allosomal-contigs '${allosomes}'
    """
    """
    export XDG_CACHE_HOME="\$PWD/.cache"
    export MPLCONFIGDIR="\$PWD/.cache/matplotlib"
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export THEANO_FLAGS="base_compiledir=\$PWD/.theano"
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}

    ${commands}
    """
}

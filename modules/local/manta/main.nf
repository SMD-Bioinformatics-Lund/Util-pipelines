process MANTA {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::manta=1.6.0 conda-forge::python=2.7.15'
    container 'community.wave.seqera.io/library/manta_python:0eb71149179b3920'

    input:
    tuple val(meta), path('reads.bam'), path('reads.bam.bai')
    tuple path('reference.fa'), path('reference.fa.fai')
    val min_scored_size
    val min_spanning_count
    val min_pass_quality

    output:
    tuple val(meta), val('manta'), path('manta.vcf.gz'), emit: vcf

    script:
    """
    cat > caller.ini <<'EOF'
    [manta]
    minScoredVariantSize = ${min_scored_size}
    minCandidateSpanningCount = ${min_spanning_count}
    minPassDiploidVariantScore = ${min_pass_quality}
    EOF
    configManta.py --bam reads.bam --referenceFasta reference.fa --runDir manta --config caller.ini
    python2 manta/runWorkflow.py -m local -j ${task.cpus} -g ${task.memory.toGiga()}
    mv manta/results/variants/diploidSV.vcf.gz manta.vcf.gz
    """
}

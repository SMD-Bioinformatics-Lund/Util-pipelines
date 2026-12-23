include { GATK_GCNV_COUNTS; GATK_GCNV_PLOIDY; GATK_GCNV_SHARD; GATK_GCNV_POSTPROCESS } from '../../modules/local/gatk_gcnv/main'

workflow GATK_GCNV {
    take:
    reads
    reference
    resources
    scripts
    allosomes
    min_quality
    olwgs
    image

    main:
    def (intervals, dictionary, ploidy, models) = resources
    def runner = scripts.resolve('run_gcnv_case.py')
    def adapter = scripts.resolve('olwgs_case.py')
    GATK_GCNV_COUNTS(reads, reference, channel.value(tuple(intervals, dictionary)),
                     runner, adapter, allosomes, olwgs, image)
    GATK_GCNV_PLOIDY(GATK_GCNV_COUNTS.out.counts, ploidy, channel.value(models), runner, olwgs, image)

    // The full metadata key includes the unique BAM label, even across depths of one sample.
    shard_inputs = GATK_GCNV_COUNTS.out.counts
        .join(GATK_GCNV_PLOIDY.out.calls, failOnMismatch: true)
        .flatMap { meta, counts, ploidy_calls ->
            models.withIndex().collect { model, index ->
                tuple(meta, counts, ploidy_calls, index, model)
            }
        }
    GATK_GCNV_SHARD(shard_inputs, runner, olwgs, image)

    // Release each BAM as soon as its last shard finishes, in the original model order.
    gathered = GATK_GCNV_SHARD.out.calls
        .groupTuple(size: models.size())
        .map { meta, indices, calls ->
            def ordered = [indices, calls].transpose().sort { it[0] }
            if (ordered*.first() != (0..<models.size()).toList()) {
                error "Missing or duplicate GATK model shards for ${meta.id}"
            }
            tuple(meta, ordered*.last())
        }
        .join(GATK_GCNV_PLOIDY.out.calls, failOnMismatch: true)
        .join(GATK_GCNV_COUNTS.out.contigs, failOnMismatch: true)
    GATK_GCNV_POSTPROCESS(gathered, dictionary, channel.value(models),
                          runner, adapter, scripts.resolve('prepare_gcnv_vcf.py'), min_quality, olwgs, image)

    emit:
    vcf = GATK_GCNV_POSTPROCESS.out.vcf
    segments = GATK_GCNV_POSTPROCESS.out.segments
}

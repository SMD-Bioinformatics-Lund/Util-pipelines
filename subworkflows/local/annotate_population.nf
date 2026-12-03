include { POPULATION_PREPARE_SOURCE } from '../../modules/local/population/prepare_source/main'
include { POPULATION_PREPARE_QUERY } from '../../modules/local/population/prepare_query/main'
include { POPULATION_MATCH } from '../../modules/local/population/match/main'
include { POPULATION_APPLY } from '../../modules/local/population/apply/main'

workflow ANNOTATE_POPULATION {
    take:
    variants
    sources
    fai
    scripts

    main:
    population_script = channel.value(scripts.resolve('population.py'))
    POPULATION_PREPARE_SOURCE(channel.fromList(sources), channel.value(fai), population_script,
                              channel.value(scripts.resolve('contig_aliases.py')))
    POPULATION_PREPARE_QUERY(variants, population_script)
    pairs = POPULATION_PREPARE_QUERY.out.query.combine(POPULATION_PREPARE_SOURCE.out.bundle)
    POPULATION_MATCH(pairs, channel.value(scripts.resolve('match.py')))
    matches = POPULATION_MATCH.out.matches.groupTuple(size: sources.size())
    bundles = POPULATION_PREPARE_SOURCE.out.bundle.map { name, bundle -> bundle }.toSortedList { it.name }
    POPULATION_APPLY(variants.join(matches, failOnMismatch: true), bundles, population_script)

    emit:
    vcf = POPULATION_APPLY.out.vcf
    evidence = POPULATION_APPLY.out.evidence
    manifests = POPULATION_PREPARE_SOURCE.out.manifest
}

process SVDB_QUERY {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::svdb=2.12.2'
    container 'quay.io/biocontainers/svdb:2.12.2--py312hfcd9dac_0'

    input:
    tuple val(meta), path('variants.vcf')
    path(artefact, stageAs: 'artefact/*')
    val normalize_contigs
    path 'contig_aliases.py'

    output:
    tuple val(meta), path('artefact.vcf'), emit: vcf

    script:
    def query = normalize_contigs ? 'query.vcf' : 'variants.vcf'
    def prepare_query = normalize_contigs ?
        'python contig_aliases.py variants.vcf artefact/* > query.vcf' : ''
    """
    if grep -qm1 '^[^#]' variants.vcf; then
        ${prepare_query}
        svdb --query --query_vcf ${query} --db artefact/* --overlap 0.7 --bnd_distance 25000 \\
            --in_occ Obs --out_occ ACOUNT --in_frq Frq --out_frq AFRQ \\
            --ins_distance 0 --ins_svlen_ratio 0 --ins_seq_similarity 0 > artefact.vcf
    else
        cp variants.vcf artefact.vcf
    fi
    """
}

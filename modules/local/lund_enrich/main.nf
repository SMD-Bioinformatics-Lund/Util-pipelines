process LUND_ENRICH {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::pysam=0.24.1'
    container 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'

    input:
    tuple val(meta), path('variants.vcf'), path('vep.vcf'), path('annotsv.tsv'),
          path(artefact, stageAs: 'artefact.vcf'), path(no_clinvar, stageAs: 'annotsv.no_clinvar.tsv'),
          path(no_clinvar_dbvar, stageAs: 'annotsv.no_clinvar_dbvar.tsv')
    tuple path('enrich.py'), path('annotsv_join.py')
    path(omim, stageAs: 'omim.txt')
    tuple path(dbvar_del, stageAs: 'dbvar/del'), path(dbvar_dup, stageAs: 'dbvar/dup'),
          path(dbvar_ins, stageAs: 'dbvar/ins'), path(dbvar_headers, stageAs: 'dbvar/headers.txt')
    val pli

    output:
    tuple val(meta), path('annotations.vcf'), emit: vcf
    tuple val(meta), path('unannotated.vcf.gz'), path('unannotated.vcf.gz.tbi'), emit: unannotated

    script:
    def extra = [omim ? '--omim omim.txt' : '',
                 dbvar_del ? '--dbvar dbvar' : '',
                 artefact ? '--artefact artefact.vcf' : '',
                 no_clinvar ? '--annotsv-no-clinvar annotsv.no_clinvar.tsv' : '',
                 no_clinvar_dbvar ? '--annotsv-no-clinvar-dbvar annotsv.no_clinvar_dbvar.tsv' : '',
                 pli ? '--pli' : ''].join(' ')
    """
    python -B enrich.py --sample '${meta.sample}' --sex '${meta.sex}' ${extra}
    """
}

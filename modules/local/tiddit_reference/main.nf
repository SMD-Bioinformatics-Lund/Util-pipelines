process TIDDIT_REFERENCE {
    label 'process_medium'

    conda 'bioconda::tiddit=3.9.7'
    container 'quay.io/biocontainers/tiddit:3.9.7--py312hfcd9dac_0'

    input:
    path 'reference.fa'

    output:
    path 'reference.fa.{amb,ann,bwt,pac,sa}', emit: indexes

    script:
    """
    bwa index reference.fa
    """
}

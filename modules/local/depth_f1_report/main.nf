process DEPTH_F1_REPORT {
    conda 'conda-forge::r-base=4.5.2'
    container 'rocker/r-ver:4.5.2'

    input:
    path 'metrics.tsv'
    path 'coverage.csv'
    path 'depth_f1.R'

    output:
    tuple path('depth_vs_f1.tsv'), path('depth_vs_f1.svg'), emit: report

    script:
    """
    Rscript --vanilla depth_f1.R
    """
}

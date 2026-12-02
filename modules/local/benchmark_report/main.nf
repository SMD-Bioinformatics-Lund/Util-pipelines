process BENCHMARK_REPORT {
    conda 'conda-forge::r-base=4.5.2'
    container 'rocker/r-ver:4.5.2'

    input:
    path 'metrics.tsv'
    path(coverage, stageAs: 'coverage.csv')
    path 'report.R'
    val plots

    output:
    tuple path('depth_vs_f1.tsv'), path('depth_vs_f1.svg'), optional: true, emit: depth
    tuple path('metric_bars.svg'), path('precision_recall.svg'), optional: true, emit: plots

    script:
    """
    Rscript --vanilla report.R ${plots}
    """
}

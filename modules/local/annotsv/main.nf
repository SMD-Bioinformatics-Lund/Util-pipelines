process ANNOTSV {
    tag { meta.id }
    label 'process_medium'

    conda { "bioconda::annotsv=${version}" }
    container { image }

    input:
    tuple val(meta), path('variants.vcf')
    path 'annotations'
    tuple val(version), val(image)

    output:
    tuple val(meta), path('annotsv.tsv'), emit: tsv

    script:
    """
    if grep -qm1 '^[^#]' variants.vcf; then
        AnnotSV -SvinputFile variants.vcf -annotationMode full -annotationsDir annotations \\
            -outputDir annotsv -includeCI 0 -genomeBuild GRCh38 -SVminSize 50
        reports=(annotsv/*.annotated.tsv)
        if [[ \"\${#reports[@]}\" -ne 1 || ! -s \"\${reports[0]}\" ]]; then
            echo 'AnnotSV did not produce exactly one annotated TSV' >&2
            exit 1
        fi
        cp "\${reports[0]}" annotsv.tsv
    else
        printf 'AnnotSV_ID\\tACMG_class\\n' > annotsv.tsv
    fi
    """
}

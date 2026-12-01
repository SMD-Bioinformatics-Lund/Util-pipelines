process VCF_SORT_INDEX {
    tag { "${meta.id}:${source}" }

    conda 'bioconda::bcftools=1.24'
    container 'quay.io/biocontainers/bcftools:1.24--h118bc1c_4'

    input:
    tuple val(meta), val(source), path('input.vcf')

    output:
    tuple val(meta), val(source), path("${source}.vcf.gz"), path("${source}.vcf.gz.tbi"), emit: vcf

    script:
    """
    sample=\$(bcftools query -l input.vcf)
    if [[ "\$sample" != '${meta.sample}' ]]; then
        echo 'VCF must contain exactly the sample named in the CSV' >&2
        exit 1
    fi
    bcftools sort -Oz -o "${source}.vcf.gz" input.vcf
    bcftools index --tbi "${source}.vcf.gz"
    """
}

process VEP_SV {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::ensembl-vep=115.2'
    container 'quay.io/biocontainers/ensembl-vep:115.2--pl5321h2a3209d_1'

    input:
    tuple val(meta), path('variants.vcf')
    tuple path('reference.fa'), path('reference.fa.fai')
    tuple path('cache'), path('plugins'), path(synonyms, stageAs: 'synonyms/*'),
          path('gnomad.vcf.gz'), path('gnomad.vcf.gz.tbi')
    path(pli, stageAs: 'pli_values.txt')

    output:
    tuple val(meta), path('vep.vcf'), emit: vcf

    script:
    def pli_args = pli ? '--plugin pLI,pli_values.txt' : ''
    """
    if grep -qm1 '^[^#]' variants.vcf; then
        vep --input_file variants.vcf --output_file vep.vcf --format vcf --vcf --no_stats \\
            --offline --cache --merged --assembly GRCh38 --dir_cache cache --dir_plugins plugins \\
            --fasta reference.fa --fork ${task.cpus} --symbol --canonical --sift b --polyphen b \\
            --ccds --hgvs --numbers --domains --regulatory --protein --biotype --af --af_1kg \\
            --max_af --pubmed --uniprot --mane --tsl --appris --variant_class --gene_phenotype --mirna \\
            --synonyms synonyms/* --plugin LoFtool ${pli_args} --max_sv_size 50000000 --distance 200 \\
            --custom 'file=gnomad.vcf.gz,short_name=gnomad,fields=AF%FREQ_HOMALT%SVTYPE,format=vcf,reciprocal=1,overlap_cutoff=70,same_type=1' \\
            2>vep.stderr.log || { cat vep.stderr.log >&2; exit 1; }
        cat vep.stderr.log >&2
        if grep -Eqi 'Failed to (compile|instantiate) plugin' vep.stderr.log; then
            exit 1
        fi
    else
        cp variants.vcf vep.vcf
    fi
    """
}

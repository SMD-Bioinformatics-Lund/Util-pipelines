process SAMTOOLS_INDEX {
    tag { meta.id }
    label 'process_medium'

    conda 'bioconda::samtools=1.22.1'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0'

    input:
    tuple val(meta), path('reads.bam')
    path(fai, stageAs: 'reference.fa.fai')

    output:
    tuple val(meta), path('reads.bam.bai'), emit: bai

    script:
    def check_reference = fai ? """
    samtools view -H reads.bam | awk -F '\t' -v sample='${meta.sample}' '
        NR == FNR { lengths[\$1] = \$2; next }
        \$1 == "@HD" { sorted = \$0 ~ /\tSO:coordinate(\t|\$)/ }
        \$1 == "@RG" {
            groups++
            match_sample = 0
            for (i = 2; i <= NF; i++) if (\$i == "SM:" sample) match_sample = 1
            if (!match_sample) bad_sample = 1
        }
        \$1 == "@SQ" {
            contig = ""; length_bp = ""
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) contig = substr(\$i, 4)
                if (\$i ~ /^LN:/) length_bp = substr(\$i, 4)
            }
            if (!(contig in lengths) || lengths[contig] != length_bp) bad_reference = 1
        }
        END {
            if (!sorted || !groups || bad_sample || bad_reference) exit 1
        }
    ' reference.fa.fai - || {
        echo 'BAM must be coordinate sorted, have matching read-group SM values, and use the provided reference contigs' >&2
        exit 1
    }
    """ : ''
    """
    samtools quickcheck reads.bam
    ${check_reference}
    samtools index -@ ${task.cpus - 1} reads.bam
    """
}

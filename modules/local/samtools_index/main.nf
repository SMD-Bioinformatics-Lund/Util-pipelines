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
    set -o pipefail
    samtools view -H reads.bam | awk -F '\t' -v sample='${meta.sample}' '
        function report_error(message) {
            print message > "/dev/stderr"
            invalid = 1
        }
        FILENAME == ARGV[1] {
            lengths[\$1] = \$2
            reference_contigs++
            next
        }
        \$1 == "@HD" { sorted = \$0 ~ /\tSO:coordinate(\t|\$)/ }
        \$1 == "@RG" {
            groups++
            has_sample = match_sample = 0
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SM:.+/) has_sample = 1
                if (\$i == "SM:" sample) match_sample = 1
            }
            if (!has_sample) missing_sample++
            else if (!match_sample) bad_sample++
        }
        \$1 == "@SQ" {
            contig = ""; length_bp = ""
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) contig = substr(\$i, 4)
                if (\$i ~ /^LN:/) length_bp = substr(\$i, 4)
            }
            if (!(contig in lengths)) missing_contigs++
            else if (lengths[contig] != length_bp) bad_lengths++
        }
        END {
            if (!sorted) report_error("BAM header must declare SO:coordinate in @HD.")
            if (!groups) report_error("BAM header has no @RG read groups.")
            if (missing_sample) report_error(missing_sample " BAM read group(s) have no SM value.")
            if (bad_sample) report_error(bad_sample " BAM read group(s) have an SM value different from the CSV sample.")
            if (!reference_contigs) report_error("Reference FASTA index contains no contigs.")
            else if (missing_contigs) report_error(missing_contigs " BAM contig(s) are absent from the reference FASTA index.")
            if (bad_lengths) report_error(bad_lengths " BAM contig(s) have different lengths in the reference FASTA index.")
            exit (invalid ? 1 : 0)
        }
    ' reference.fa.fai -
    """ : ''
    """
    samtools quickcheck reads.bam
    ${check_reference}
    samtools index -@ ${task.cpus - 1} reads.bam
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TELSEQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path?,
        fasta: Path,
        fai: Path,
        telseq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.telseq.tsv"),
    )

    script:
    def args = telseq_args ?: ''
    def prefix = output_prefix ?: id
    def exome = bed ? " --exomebed=${bed}" : ""
    """
    # telseq doesn't support CRAM. See https://github.com/zd1/telseq/issues/26
    if ${bam.name.endsWith(".cram")}
    then
        samtools view -T ${fasta} -O BAM --uncompressed ${bam} |\\
        telseq ${args} ${exome} - > tmp.tsv
    else
        telseq ${args} ${exome} ${bam} > tmp.tsv
    fi

    #
    # 'bug' in telseq, messages that should be printed on stderr are printed on stdout
    # We remove them with awk
    #
    awk '/^ReadGroup/ {ok=1;} {if(ok) print;}' tmp.tsv > ${prefix}.telseq.tsv
    rm tmp.tsv

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.telseq.tsv
    """
}

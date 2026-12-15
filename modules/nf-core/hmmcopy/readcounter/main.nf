// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMCOPY_READCOUNTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path?,
        hmmcopy_readcounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("*.wig"),
    )

    script:
    def args = hmmcopy_readcounter_args ?: ''
    def prefix = output_prefix ?: id

    // Note that piping the cram directly into the tool didn't work.
    def convert_cram = bam.extension == "cram" ? "samtools view -T ${fasta} -h ${bam} -o temp.bam##idx##temp.bam.bai --write-index " : ""
    def input = bam.extension == "cram" ? "temp.bam" : "${bam}"
    def cleanup = bam.extension == "cram" ? "rm temp.bam{,.bai}" : ""
    """
    ${convert_cram}

    readCounter \\
        ${args} \\
        ${input} > ${prefix}.wig

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.wig
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UMITOOLS_EXTRACT {
    tag id
    label "process_single"
    label "process_long"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        umitools_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def args = umitools_extract_args ?: ''
    def prefix = output_prefix ?: id
    if (single_end) {
        """
        umi_tools \\
            extract \\
            -I ${reads.join(' ')} \\
            -S ${prefix}.umi_extract.fastq.gz \\
            ${args} \\
            > ${prefix}.umi_extract.log
        """
    }
    else {
        """
        umi_tools \\
            extract \\
            -I ${reads[0]} \\
            --read2-in=${reads[1]} \\
            -S ${prefix}.umi_extract_1.fastq.gz \\
            --read2-out=${prefix}.umi_extract_2.fastq.gz \\
            ${args} \\
            > ${prefix}.umi_extract.log
        """
    }

    stub:
    def prefix = output_prefix ?: id
    def output_command = ''
    if (single_end) {
        output_command = "echo '' | gzip > ${prefix}.umi_extract.fastq.gz"
    }
    else {
        output_command = "echo '' | gzip > ${prefix}.umi_extract_1.fastq.gz ;"
        output_command += "echo '' | gzip > ${prefix}.umi_extract_2.fastq.gz"
    }
    """
    touch ${prefix}.umi_extract.log
    ${output_command}
    """
}

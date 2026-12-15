// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMTOOLS_CONVERT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bamtools_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        data: file("*.{bed,fasta,fastq,json,pileup,sam,yaml}"),
    )

    script:
    def args = bamtools_convert_args ?: ''
    def prefix = output_prefix ?: id
    def format_cmd = args ==~ /-format (bed|fasta|fastq|json|pileup|sam|yaml)/
    def extension = args.replaceFirst(/^.*-format ([a-z]+).*$/, '$1')
    if (!format_cmd) {
        error("-format option must be provided in args. Possible values: bed fasta fastq json pileup sam yaml")
    }

    """
    bamtools \\
        convert \\
        ${args} \\
        -in ${bam} \\
        -out ${prefix}.${extension}
    """

    stub:
    def args = bamtools_convert_args ?: ''
    def prefix = output_prefix ?: id
    def format_cmd = args ==~ /-format (bed|fasta|fastq|json|pileup|sam|yaml)/
    def extension = args.replaceFirst(/^.*-format ([a-z]+).*$/, '$1')
    if (!format_cmd) {
        error("-format option must be provided in args. Possible values: bed fasta fastq json pileup sam yaml")
    }

    """
    touch ${prefix}.${extension}
    """
}

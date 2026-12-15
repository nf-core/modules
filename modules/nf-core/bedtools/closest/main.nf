// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_CLOSEST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_1: Path,
        input_2: List<Path>,
        fasta_fai: Path?,
        bedtools_closest_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${extension}"),
    )

    script:
    def args = bedtools_closest_args ?: ''
    def prefix = output_prefix ?: id

    extension = input_1.extension == "gz"
        ? input_1.name.replaceFirst(/^.*\.(.*)\.gz$/, '$1')
        : input_1.extension

    def reference = fasta_fai ? "-g ${fasta_fai}" : ""

    if (input_1.name == "${prefix}.${extension}" || input_2.any { f -> f.name == "${prefix}.${extension}" }) {
        error("One of the input files is called the same as the output file. Please specify another prefix.")
    }

    """
    bedtools closest \\
        ${args} \\
        -a ${input_1} \\
        -b ${input_2.join(' ')} \\
        ${reference} \\
        > ${prefix}.${extension}
    """

    stub:
    def prefix = output_prefix ?: id

    extension = input_1.extension == "gz"
        ? input_1.name.replaceFirst(/^.*\.(.*)\.gz$/, '$1')
        : input_1.extension
    """
    touch ${prefix}.${extension}
    """
}

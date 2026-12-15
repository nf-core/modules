// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_ADDNAMES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        taxonomy: Path,
        catpack_addnames_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    def args = catpack_addnames_args ?: ''
    prefix = output_prefix ?: id
    if (input.name == "${prefix}.txt") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    CAT_pack add_names \\
        ${args} \\
        -i ${input} \\
        -t ${taxonomy} \\
        -o ${prefix}.txt
    """

    stub:
    def args = catpack_addnames_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "CAT_pack add_names \\
        ${args} \\
        -i ${input} \\
        -o ${prefix}.txt"

    touch ${prefix}.txt
    """
}

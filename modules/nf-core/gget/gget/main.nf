// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GGET_GGET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files: List<Path>?,
        gget_gget_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        files: files("*[!${prefix}.${extension}]*", optional: true),
        output: file("${prefix}.${extension}", optional: true),
    )

    script:
    def args = gget_gget_args ?: ''
    def inputs = files ? files.join(' ') : ""
    prefix = output_prefix ?: id
    extension = args.startsWith("pdb")
        ? "pdb"
        : args.contains("-csv")
            ? "csv"
            : "json"
    """
    export MPLCONFIGDIR=\$PWD/.tmp
    gget \\
        ${args} \\
        -o ${prefix}.${extension} \\
        ${inputs}
    """

    stub:
    def args = gget_gget_args ?: ''
    prefix = output_prefix ?: id
    extension = args.startsWith("pdb")
        ? "pdb"
        : args.contains("-csv")
            ? "csv"
            : "json"
    """
    export MPLCONFIGDIR=\$PWD/.tmp    #included in stub to stop errors in the version string
    touch ${prefix}.${extension}
    """
}

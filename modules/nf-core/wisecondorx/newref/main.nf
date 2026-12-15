// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WISECONDORX_NEWREF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputs: List<Path>,
        wisecondorx_newref_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        npz: file("*.npz"),
    )

    script:
    def args = wisecondorx_newref_args ?: ''
    def prefix = output_prefix ?: id

    inputs.each { input ->
        if ("${input}" == "${prefix}.npz") {
            error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
        }
    }

    """
    WisecondorX \\
        newref \\
        *.npz \\
        ${prefix}.npz \\
        --cpus ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    inputs.each { input ->
        if ("${input}" == "${prefix}.npz") {
            error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
        }
    }

    """
    touch ${prefix}.npz
    """
}

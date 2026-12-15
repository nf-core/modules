// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDB_BUILD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_type: String,
        svdb_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file("*.db"),
    )

    script:
    def args = svdb_build_args ?: ''
    def prefix = output_prefix ?: id
    if (!(input_type ==~ /folder|files/)) {
        error("Unrecognised input type. Options are: 'folder', 'files'")
    }

    """
    svdb \\
        --build \\
        ${args} \\
        --${input_type} ${input.join(' ')} \\
        --prefix ${prefix}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.db

    """
}

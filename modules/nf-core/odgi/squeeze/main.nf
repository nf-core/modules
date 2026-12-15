// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_SQUEEZE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graphs: Set<Path>,
        odgi_squeeze_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        graph: file("*.og"),
    )

    script:
    def args = odgi_squeeze_args ?: ''
    def prefix = output_prefix ?: id
    """
    ls *.og > files
    odgi \\
        squeeze \\
        ${args} \\
        --threads ${task.cpus} \\
        --input-graphs files \\
        -o ${prefix}.og
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.og
    """
}

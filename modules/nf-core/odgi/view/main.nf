// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_VIEW {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_view_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("*.gfa"),
    )

    script:
    def args = odgi_view_args ?: ''
    def prefix = output_prefix ?: id
    """
    odgi \\
        view \\
        --threads ${task.cpus} \\
        --idx ${graph} \\
        --to-gfa \\
        ${args} > ${prefix}.gfa
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gfa
    """
}

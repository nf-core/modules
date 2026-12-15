// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_BUILD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        og: file("*.og"),
    )

    script:
    def args = odgi_build_args ?: ''
    def prefix = output_prefix ?: id
    """
    odgi \\
        build \\
        --threads ${task.cpus} \\
        --gfa ${graph} \\
        --out ${prefix}.og \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.og
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PNEUMOCAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        pneumocat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xml: file("*.xml"),
        txt: file("*.txt"),
    )

    script:
    def args = pneumocat_args ?: ''
    """
    PneumoCaT.py \\
        --input_directory ./ \\
        ${args} \\
        --threads ${task.cpus} \\
        --output_dir .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.results.xml
    touch ${prefix}.txt
    """
}

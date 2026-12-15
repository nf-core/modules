// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HYPHY_GARD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        hyphy_gard_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        log: file("*_output.txt"),
    )

    script:
    def args = hyphy_gard_args ?: ''
    def prefix = output_prefix ?: id
    """
    hyphy gard \\
        CPU=${task.cpus} \\
        --alignment ${alignment} \\
        --output ${prefix}_GARD.json \\
        ${args} \\
        > ${prefix}_GARD_output.txt
    """

    stub:
    def args = hyphy_gard_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_GARD.json
    touch ${prefix}_GARD_output.txt
    """
}

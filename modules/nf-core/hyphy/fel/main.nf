// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HYPHY_FEL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        tree: Path,
        hyphy_fel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        log: file("*_output.txt"),
    )

    script:
    def args = hyphy_fel_args ?: ''
    def prefix = output_prefix ?: id
    """
    hyphy fel \\
        CPU=${task.cpus} \\
        --alignment ${alignment} \\
        --tree ${tree} \\
        --output ${prefix}_FEL.json \\
        ${args} \\
        > ${prefix}_FEL_output.txt
    """

    stub:
    def args = hyphy_fel_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_FEL.json
    touch ${prefix}_FEL_output.txt
    """
}

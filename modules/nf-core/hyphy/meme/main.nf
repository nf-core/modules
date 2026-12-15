// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HYPHY_MEME {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        tree: Path,
        hyphy_meme_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        log: file("*_output.txt"),
    )

    script:
    def args = hyphy_meme_args ?: ''
    def prefix = output_prefix ?: id
    """
    hyphy meme \\
        CPU=${task.cpus} \\
        --alignment ${alignment} \\
        --tree ${tree} \\
        --output ${prefix}_MEME.json \\
        ${args} \\
        > ${prefix}_MEME_output.txt
    """

    stub:
    def args = hyphy_meme_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_MEME.json
    touch ${prefix}_MEME_output.txt
    """
}

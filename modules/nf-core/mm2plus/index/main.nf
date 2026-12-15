// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MM2PLUS_INDEX {
    label 'process_low'

    // Note: the versions here need to match the versions used in mm2plus/align
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mm2plus_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("*.mmi"),
    )

    script:
    def args = mm2plus_index_args ?: ''
    """
    mm2plus \\
        -t ${task.cpus} \\
        -d ${fasta.baseName}.mmi \\
        ${args} \\
        ${fasta}
    """

    stub:
    """
    touch ${fasta.baseName}.mmi
    """
}

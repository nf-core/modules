// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAPAD_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mapad_index_args: String?
    )

    stage:
    stageAs fasta, 'mapad/*'

    output:
    record(
        id: id,
        index: file("mapad/", type: 'dir'),
    )

    script:
    def args = mapad_index_args ?: ''
    """
    mapad \\
        index \\
        ${args} \\
        --reference ${fasta} \\
        --threads ${task.cpus}
    """

    stub:
    """
    touch ${fasta}.{tbw,tle,toc,tos,tpi,trt,tsa}
    """
}

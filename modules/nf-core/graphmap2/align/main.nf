// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRAPHMAP2_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path,
        index: Path,
        graphmap2_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sam: file("*.sam"),
    )

    script:
    def args = graphmap2_align_args ?: ''
    def prefix = output_prefix ?: id
    """
    graphmap2 \\
        align \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        -i ${index} \\
        -d ${reads} \\
        -o ${prefix}.sam \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.sam
    """
}

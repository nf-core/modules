// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEGEMEHL_INDEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        segemehl_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.idx"),
    )

    script:
    def args = segemehl_index_args ?: ''
    def prefix = output_prefix ?: fasta.baseName
    """
    segemehl.x \\
        -t ${task.cpus} \\
        -d ${fasta} \\
        -x ${prefix}.idx \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: fasta.baseName
    """
    touch ${prefix}.idx
    """
}

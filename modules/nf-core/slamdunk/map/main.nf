// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SLAMDUNK_MAP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path,
        slamdunk_map_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = slamdunk_map_args ?: ''
    def prefix = output_prefix ?: id

    if ("${input}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    slamdunk \\
        map \\
        -r ${fasta} \\
        -t ${task.cpus} \\
        -o outputs \\
        ${args} \\
        ${input}

    mv outputs/*.bam ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id

    if ("${input}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}

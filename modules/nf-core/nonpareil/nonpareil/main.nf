// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NONPAREIL_NONPAREIL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        format: String,
        mode: String,
        nonpareil_nonpareil_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        npa: file("*.npa"),
        npc: file("*.npc"),
        npl: file("*.npl"),
        npo: file("*.npo"),
    )

    script:
    def args = nonpareil_nonpareil_args ?: ''
    def prefix = output_prefix ?: id
    def mem_mb = task.memory.toMega()
    """
    nonpareil \\
        -s ${reads} \\
        -f ${format} \\
        -T ${mode} \\
        -t ${task.cpus} \\
        -R ${mem_mb} \\
        -b ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.npa
    touch ${prefix}.npc
    touch ${prefix}.npl
    touch ${prefix}.npo
    """
}

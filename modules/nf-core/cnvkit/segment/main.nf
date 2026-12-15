// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_SEGMENT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cnr: Path,
        cnvkit_segment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        segments: file("*.cns"),
    )

    script:
    def args = cnvkit_segment_args ?: ''
    def prefix = output_prefix ?: id
    """
    cnvkit.py segment \\
        ${cnr} \\
        ${args} \\
        --processes ${task.cpus} \\
        --output ${prefix}.cns
    """

    stub:
    def args = cnvkit_segment_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.cns
    """
}

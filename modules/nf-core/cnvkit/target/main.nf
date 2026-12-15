// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_TARGET {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        baits: Path,
        annotation: Path?,
        cnvkit_target_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def prefix = output_prefix ?: id
    def annotate_cmd = annotation ? "--annotate ${annotation}" : ""
    """
    cnvkit.py \\
        target \\
        ${baits} \\
        ${annotate_cmd} \\
        ${cnvkit_target_args ?: ''} \\
        --output ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}

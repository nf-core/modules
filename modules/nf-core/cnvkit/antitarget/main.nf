// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_ANTITARGET {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        targets: Path,
        cnvkit_antitarget_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    cnvkit.py \\
        antitarget \\
        ${targets} \\
        --output ${prefix}.antitarget.bed \\
        ${cnvkit_antitarget_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.antitarget.bed
    """
}

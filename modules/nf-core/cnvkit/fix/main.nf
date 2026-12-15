// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_FIX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        targetcoverage: Path,
        antitargetcoverage: Path,
        reference: Path,
        cnvkit_fix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        copy_number_ratio: file("*.cnr"),
    )

    script:
    def args = cnvkit_fix_args ?: ''
    def prefix = output_prefix ?: id

    """
    cnvkit.py fix \\
        ${targetcoverage} \\
        ${antitargetcoverage} \\
        ${reference} \\
        ${args} \\
        --output ${prefix}.cnr
    """

    stub:
    def args = cnvkit_fix_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.cnr
    """
}

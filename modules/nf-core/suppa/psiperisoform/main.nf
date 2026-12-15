// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUPPA_PSIPERISOFORM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        expression: Path,
        gtf: Path,
        suppa_psiperisoform_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        psi: file("*.psi"),
    )

    script:
    def args = suppa_psiperisoform_args ?: ''
    def prefix = output_prefix ?: id
    """
    suppa.py \\
        psiPerIsoform \\
        --expression ${expression} \\
        --gtf ${gtf} \\
        --output-file ${prefix}.psi \\
        ${args}
    """

    stub:
    def args = suppa_psiperisoform_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.psi
    """
}

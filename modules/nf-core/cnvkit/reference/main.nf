// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_REFERENCE {
    tag "${fasta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        targets: Path,
        antitargets: Path,
        cnvkit_reference_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cnn: file("*.cnn"),
    )

    script:
    def args = cnvkit_reference_args ?: ''
    def prefix = output_prefix ?: targets.baseName

    """
    cnvkit.py \\
        reference \\
        --fasta ${fasta} \\
        --targets ${targets} \\
        --antitargets ${antitargets} \\
        --output ${prefix}.reference.cnn \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: targets.baseName

    """
    touch ${prefix}.reference.cnn
    """
}

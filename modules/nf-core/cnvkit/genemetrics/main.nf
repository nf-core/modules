// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_GENEMETRICS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cnr: Path,
        cns: Path?,
        cnvkit_genemetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    def segments = cns ? "--segment ${cns}" : ""
    """
    cnvkit.py \\
        genemetrics \\
        ${cnr} \\
        ${segments} \\
        --output ${prefix}.tsv \\
        ${cnvkit_genemetrics_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

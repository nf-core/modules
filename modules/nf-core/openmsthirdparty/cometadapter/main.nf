// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMSTHIRDPARTY_COMETADAPTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mzml: Path,
        fasta: Path,
        openmsthirdparty_cometadapter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxml: file("*.idXML"),
        pin: file("*.tsv", optional: true),
    )

    script:
    def args = openmsthirdparty_cometadapter_args ?: ''
    def prefix = output_prefix ?: id

    """
    CometAdapter \\
        -in ${mzml} \\
        -database ${fasta} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.idXML
    touch ${prefix}_pin.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRONA_KTIMPORTTEXT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: Path,
        krona_ktimporttext_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file('*.html'),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ktImportText  \\
        ${krona_ktimporttext_args ?: ''} \\
        -o ${prefix}.html \\
        ${report}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    """
}

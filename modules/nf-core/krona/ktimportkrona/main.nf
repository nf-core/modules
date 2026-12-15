// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRONA_KTIMPORTKRONA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        html: Set<Path>,
        krona_ktimportkrona_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("${prefix}.html"),
    )

    script:
    def args = krona_ktimportkrona_args ?: ''
    prefix = output_prefix ?: 'krona.krona'
    """
    ktImportKrona ${html.join(' ')} \\
        -o ${prefix}.html \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: 'krona.krona'
    """
    touch ${prefix}.html
    """
}

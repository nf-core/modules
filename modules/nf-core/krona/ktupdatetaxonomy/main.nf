// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRONA_KTUPDATETAXONOMY {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        krona_ktupdatetaxonomy_args: String?
    )

    output:
    record(
        db: file('taxonomy/taxonomy.tab')
    )

    script:
    """
    ktUpdateTaxonomy.sh \\
        ${krona_ktupdatetaxonomy_args ?: ''} \\
        taxonomy/
    """

    stub:
    """
    mkdir taxonomy
    touch taxonomy/taxonomy.tab
    """
}

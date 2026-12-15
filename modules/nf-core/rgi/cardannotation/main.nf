// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RGI_CARDANNOTATION {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        card: Path,
        rgi_cardannotation_args: String?
    )

    output:
    record(
        id: id,
        db: file("card_database_processed", type: 'dir'),
        tool_version: env('RGI_VERSION'),
        db_version: env('DB_VERSION'),
    )

    script:
    def args = rgi_cardannotation_args ?: ''

    """
    rgi card_annotation \\
        -i ${card}/card.json \\
        ${args}

    DB_VERSION=\$(ls card_database_*_all.fasta | sed "s/card_database_v\\([0-9].*[0-9]\\).*/\\1/")

    mkdir card_database_processed
    mv card*.fasta card_database_processed
    cp ${card}/* card_database_processed

    RGI_VERSION=\$(rgi main --version)
    """

    stub:
    """
    touch card.fasta
    touch card_all.fasta

    mkdir card_database_processed
    mv card*.fasta card_database_processed

    RGI_VERSION=\$(rgi main --version)
    DB_VERSION=stub_version
    """
}

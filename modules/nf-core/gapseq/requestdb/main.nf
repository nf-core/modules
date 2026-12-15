// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_REQUESTDB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxon: String
    )

    output:
    record(
        id: id,
        db: file("gapseq_db"),
    )

    script:
    """
    # Download the reference sequence database into a local directory.
    # gapseq resolves -D with readlink -f and sets userdir=true, so no
    # \$HOME/.gapseq/seq fallback is used.
    gapseq \\
        update-sequences \\
        -t ${taxon} \\
        -D gapseq_db
    """

    stub:
    """
    mkdir -p gapseq_db
    touch gapseq_db/seq_${taxon}.fa
    """
}

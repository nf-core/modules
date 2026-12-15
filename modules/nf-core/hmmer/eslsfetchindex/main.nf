// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_ESLSFETCHINDEX {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqfile: Path
    )

    output:
    record(
        id: id,
        ssi: file("${seqfile}.ssi"),
    )

    script:
    """
    esl-sfetch --index ${seqfile}
    """

    stub:
    """
    touch ${seqfile}.ssi
    """
}

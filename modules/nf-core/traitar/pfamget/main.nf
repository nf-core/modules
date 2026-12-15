// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRAITAR_PFAMGET {
    tag "PFAM database"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    output:
    record(
        pfam_db: file("pfam_data", type: 'dir')
    )

    script:
    """
    traitar pfam pfam_data

    """

    stub:
    """
    mkdir -p pfam_data
    touch pfam_data/Pfam-A.hmm
    """
}

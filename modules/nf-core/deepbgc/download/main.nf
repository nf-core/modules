// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPBGC_DOWNLOAD {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    output:
    record(
        db: file("deepbgc_db", type: 'dir')
    )

    script:

    """
    export DEEPBGC_DOWNLOADS_DIR='./deepbgc_db'

    deepbgc \\
        download
    """

    stub:
    """
    mkdir -p deepbgc_db/0.1.0/classifier deepbgc_db/0.1.0/detector deepbgc_db/common

    touch deepbgc_db/common/Pfam-A.31.0.clans.tsv
    touch deepbgc_db/common/Pfam-A.31.0.hmm.{,h3f,h3i,h3m,h3p}

    touch deepbgc_db/0.1.0/classifier/product_{activity,class}.pkl
    touch deepbgc_db/0.1.0/detector/clusterfinder_{geneborder,original,retrained}.pkl
    touch deepbgc_db/0.1.0/detector/deepbgc.pkl
    """
}

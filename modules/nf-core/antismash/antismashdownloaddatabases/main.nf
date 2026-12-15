// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANTISMASH_ANTISMASHDOWNLOADDATABASES {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        antismash_antismashdownloaddatabases_args: String?
    )

    output:
    record(
        database: file("antismash_db", type: 'dir')
    )

    script:
    def args = antismash_antismashdownloaddatabases_args ?: ''
    """
    download-antismash-databases \\
        --database-dir antismash_db \\
        ${args}
    """

    stub:
    def args = antismash_antismashdownloaddatabases_args ?: ''
    """
    echo "download-antismash-databases --database-dir antismash_db ${args}"

    mkdir antismash_db
    mkdir antismash_db/as-js
    mkdir antismash_db/clusterblast
    mkdir antismash_db/clustercompare
    mkdir antismash_db/comparippson
    mkdir antismash_db/knownclusterblast
    mkdir antismash_db/mite
    mkdir antismash_db/nrps_pks
    mkdir antismash_db/pfam
    mkdir antismash_db/resfam
    mkdir antismash_db/tigrfam
    """
}

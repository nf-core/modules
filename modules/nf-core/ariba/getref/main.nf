// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARIBA_GETREF {
    tag db_name
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_name: String
    )

    output:
    record(
        id: id,
        db: file("${db_name}.tar.gz"),
    )

    script:
    """
    # Download, format database, and tarball it
    ariba \\
        getref \\
        ${db_name} \\
        ${db_name}

    ariba \\
        prepareref \\
        -f ${db_name}.fa \\
        -m ${db_name}.tsv \\
        ${db_name}

    tar -zcvf ${db_name}.tar.gz ${db_name}/
    """

    stub:
    """
    echo "" | gzip > ${db_name}.tar.gz
    """
}

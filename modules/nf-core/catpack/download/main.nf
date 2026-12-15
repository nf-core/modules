// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_DOWNLOAD {
    tag id
    label 'process_single'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db: String,
        catpack_download_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}/*.${db}.gz"),
        names: file("${prefix}/*.names.dmp"),
        nodes: file("${prefix}/*.nodes.dmp"),
        acc2tax: file("${prefix}/*accession2taxid*.gz"),
        log: file("${prefix}/*.log"),
    )

    script:
    def args = catpack_download_args ?: ''
    prefix = output_prefix ?: id
    """
    CAT_pack \\
        download \\
        ${args} \\
        --db ${db} \\
        -o ${prefix}/
    """

    stub:
    def args = catpack_download_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "CAT_pack \\
        download \\
        ${args} \\
        --db ${db}
        -o ${prefix}/"

    mkdir ${prefix}/
    echo "" | gzip > ${prefix}/${prefix}.${db}.gz
    touch ${prefix}/${prefix}.names.dmp
    touch ${prefix}/${prefix}.nodes.dmp
    echo "" | gzip > ${prefix}/${prefix}.accession2taxid.gz
    touch ${prefix}/${prefix}.log
    """
}

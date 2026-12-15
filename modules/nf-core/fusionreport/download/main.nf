// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUSIONREPORT_DOWNLOAD {
    tag 'fusionreport'
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fusionreport_download_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusionreport_ref: file(prefix),
    )

    script:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    fusion_report download ${fusionreport_download_args ?: ''} ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/cosmic.db
    touch ${prefix}/fusiongdb2.db
    touch ${prefix}/mitelman.db
    touch ${prefix}/DB-timestamp.txt
    touch ${prefix}/fusion_report.log
    """
}

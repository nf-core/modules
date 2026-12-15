// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CADDSV_GET {
    tag "CADDSV ${flag}"
    label 'process_single'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        flag: String,
        caddsv_get_args: String?
    )

    output:
    record(
        id: id,
        annotations: file("caddsv_annotations"),
    )

    script:
    if (!['annotations', 'segmentnt'].contains(flag)) {
        error("Invalid caddsv get flag: '${flag}'. Expected 'annotations' or 'segmentnt'.")
    }
    """
    caddsv get ${flag} \\
        --annotations-dir "caddsv_annotations" \\
        ${caddsv_get_args ?: ''}
    """

    stub:
    """
    mkdir -p caddsv_annotations
    touch caddsv_annotations/stub.txt
    """
}

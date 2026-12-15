// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNOTSV_INSTALLANNOTATIONS {
    tag 'AnnotSV annotations'
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        annotsv_version: String?,
        exomiser_version: String?
    )

    output:
    record(
        id: id,
        annotations: file("AnnotSV_annotations", type: 'dir'),
    )

    script:
    def annotsv_v = annotsv_version ?: ''
    def exomiser_v = exomiser_version ?: ''

    if ((!annotsv_v) != (!exomiser_v)) {
        error("Must supply both annotsv_version and exomiser_version or neither")
    }
    """
    INSTALL_annotations.sh  ${annotsv_v} ${exomiser_v}
    """

    stub:
    def annotsv_v = annotsv_version ?: ''
    def exomiser_v = exomiser_version ?: ''

    if ((!annotsv_v) != (!exomiser_v)) {
        error("Must supply both annotsv_version and exomiser_version or neither")
    }
    """
    mkdir AnnotSV_annotations
    touch AnnotSV_annotations/stub_file.txt
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLASTID_METAGENEGENERATE {
    tag "${annotation}"
    label "process_low"

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        annotation: Path,
        plastid_metagenegenerate_args: String?
    )

    output:
    record(
        id: id,
        rois_txt: file("*_rois.txt"),
        rois_bed: file("*_rois.bed"),
    )

    script:
    def args = plastid_metagenegenerate_args ?: ''
    """
    metagene generate \\
        "${annotation.baseName}" \\
        --annotation_files "${annotation}" \\
        ${args}
    """

    stub:
    """
    touch ${annotation.baseName}_rois.txt
    touch ${annotation.baseName}_rois.bed
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICOUNTMINI_METAGENE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        segmentation: Path,
        icountmini_metagene_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("metagene_*/*plot_data.tsv"),
        png: file("metagene_*/*.png", optional: true),
    )

    script:
    def args = icountmini_metagene_args ?: ''
    def prefix = output_prefix ?: id

    """
    mv ${bed} ${prefix}.bed

    iCount-Mini metagene \\
        ${prefix}.bed \\
        ${segmentation} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p metagene_${prefix}
    touch metagene_${prefix}/${prefix}_plot_data.tsv
    """
}

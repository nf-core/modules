// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAINWARPY_TRANSFORMSEGMASK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hne_img: Path,
        multiplx_img: Path,
        seg_mask: Path,
        tform_map: Path,
        fixed_img: String,
        final_sz: String,
        stainwarpy_transformsegmask_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        transformed_seg_mask: file("*_transformed_segmentation_mask.ome.tif"),
    )

    script:
    def args = stainwarpy_transformsegmask_args ?: ''
    def prefix = output_prefix ?: id
    """
    stainwarpy \\
        transform-seg-mask \\
        ${seg_mask} \\
        ${multiplx_img} \\
        ${hne_img} \\
        . \\
        ${tform_map} \\
        ${fixed_img} \\
        ${final_sz} \\
        ${args}

    mv transformed_segmentation_mask.ome.tif ${prefix}_transformed_segmentation_mask.ome.tif
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_transformed_segmentation_mask.ome.tif
    """
}

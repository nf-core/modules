// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAINWARPY_REGISTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hne_img: Path,
        multiplx_img: Path,
        fixed_img: String,
        final_sz: String,
        stainwarpy_register_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reg_image: file("*_transformed_image.ome.tif"),
        reg_metrics_tform: file("*_registration_metrics_tform_map.json"),
        tform_map: file("*_feature_based_transformation_map.npy"),
    )

    script:
    def args = stainwarpy_register_args ?: ''
    def prefix = output_prefix ?: id

    """
    stainwarpy \\
        register \\
        ${multiplx_img} \\
        ${hne_img} \\
        . \\
        ${fixed_img} \\
        ${final_sz} \\
        ${args}

    mv 0_final_channel_image.ome.tif ${prefix}_transformed_image.ome.tif
    mv registration_metrics_tform_map.json ${prefix}_registration_metrics_tform_map.json
    mv feature_based_transformation_map.npy ${prefix}_feature_based_transformation_map.npy
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_transformed_image.ome.tif
    touch ${prefix}_registration_metrics_tform_map.json
    touch ${prefix}_feature_based_transformation_map.npy
    """
}

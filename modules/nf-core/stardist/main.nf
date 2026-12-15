// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STARDIST {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image: Path,
        model_name: String?,
        model_path: Path?,
        stardist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mask: file("*.stardist.tif"),
    )

    script:
    def args = stardist_args ?: ''
    def model_command = model_path ? "-m ${model_path}" : model_name ? "-m ${model_name}" : ""
    """
    stardist-predict2d \\
        -i ${image} \\
        -o . \\
        ${model_command} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.stardist.tif
    """
}

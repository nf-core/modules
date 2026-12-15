// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPLIFY_PREDICT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        faa: Path,
        model_dir: Path?,
        amplify_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file('*.tsv'),
    )

    script:
    def args = amplify_predict_args ?: ''
    def prefix = output_prefix ?: id
    def custom_model_dir = model_dir ? "-md ${model_dir}" : ""
    """
    AMPlify \\
        ${args} \\
        ${custom_model_dir} \\
        -s '${faa}'

    #rename output, because tool includes date and time in name
    mv *.tsv ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRDROP_BUILD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        training_set: List<Path>,
        output_prefix: String?
    )

    stage:
    stageAs training_set, 'input/*'

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    strdrop \\
        build \\
        --training-set ./input \\
        ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    """
}

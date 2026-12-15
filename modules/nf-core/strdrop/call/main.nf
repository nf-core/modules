// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRDROP_CALL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        training_set_json: Path?,
        training_set_vcfs: List<Path>?,
        strdrop_call_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs training_set_vcfs, 'input/*'

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = strdrop_call_args ?: ''
    def prefix = output_prefix ?: id
    def training_set = training_set_json ? "--training-set ${training_set_json}" : '--training-set ./input'

    if (training_set_json && training_set_vcfs) {
        error("Please provide only one of 'training_set_json' or 'training_set_vcfs' as training set input.")
    }
    """
    strdrop \\
        call \\
        ${args} \\
        ${training_set} \\
        ${vcf} \\
        ${prefix}.vcf.gz
    """

    stub:
    def args = strdrop_call_args ?: ''
    def prefix = output_prefix ?: id

    if (training_set_json && training_set_vcfs) {
        error("Please provide only one of 'training_set_json' or 'training_set_vcfs' as training set input.")
    }
    """
    echo ${args}

    echo "" | gzip > ${prefix}.vcf.gz
    """
}

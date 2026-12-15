// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPMASED_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        feature_file_table: Path,
        feature_files: Set<Path>,
        deepmased_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predictions: file("*_predictions.tsv"),
    )

    script:
    def args = deepmased_predict_args ?: ''
    def prefix = output_prefix ?: id
    """
    DeepMAsED predict \\
        ${feature_file_table} \\
        --n-procs ${task.cpus} \\
        --save-name ${prefix} \\
        --cpu-only \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_predictions.tsv
    """
}

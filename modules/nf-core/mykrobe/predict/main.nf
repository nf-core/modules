// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MYKROBE_PREDICT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqs: Path,
        species: String,
        mykrobe_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("${prefix}.csv"),
        json: file("${prefix}.json"),
    )

    script:
    def args = mykrobe_predict_args ?: ''
    prefix = output_prefix ?: id
    """
    mykrobe \\
        predict \\
        ${args} \\
        --species ${species} \\
        --threads ${task.cpus} \\
        --sample ${prefix} \\
        --format json_and_csv \\
        --output ${prefix} \\
        --seq ${seqs}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    touch ${prefix}.json
    """
}

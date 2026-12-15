// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_COMPARE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signatures: List<Path>,
        file_list: Path?,
        save_numpy_matrix: Boolean,
        save_csv: Boolean,
        sourmash_compare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*comp.npy", optional: true),
        labels: file("*comp.npy.labels.txt", optional: true),
        csv: file("*comp.csv", optional: true),
    )

    script:
    def args = sourmash_compare_args ?: ''
    def prefix = output_prefix ?: id
    def comp = save_numpy_matrix ? "--output ${prefix}_comp.npy" : ''
    def csv = save_csv ? "--csv ${prefix}_comp.csv" : ''
    if (!save_numpy_matrix && !save_csv) {
        error("Supply either save_numpy_matrix, save_csv, or both or no output will be created")
    }
    def ffile = file_list ? "--from-file ${file_list}" : ''
    def sigs = signatures ? "${signatures.toSorted { signature -> "${signature}" }.join(' ')}" : ''
    if (!file_list && !signatures) {
        error("Supply either signatures, file_list, or both")
    }
    """
    sourmash compare \\
        ${args} \\
        --processes ${task.cpus} \\
        ${comp} \\
        ${csv} \\
        ${ffile} \\
        ${sigs}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_comp.npy.labels.txt
    touch ${prefix}_comp.npy
    touch ${prefix}_comp.csv
    """
}

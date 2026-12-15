// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_PAIRWISE {
    tag id
    label 'process_low'
    // Module structure based on nf-core/sourmash/compare

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signatures: List<Path>,
        file_list: Path?,
        sourmash_pairwise_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("*pairwise.csv"),
    )

    script:
    def args = sourmash_pairwise_args ?: ''
    def prefix = output_prefix ?: id

    def combine_cmd = ''
    def pairwise_input = ''

    // input format handling
    if (file_list) {
        // file_list is a pathlist text file — use directly
        pairwise_input = "${file_list}"
    }
    else if (signatures.size() > 1) {
        // multiple individual .sig files — combine into a zip first
        pairwise_input = "${prefix}_collection.zip"
        combine_cmd = "sourmash sig cat ${signatures.toSorted { item -> "${item}" }.join(' ')} -o ${prefix}_collection.zip"
    }
    else {
        // single file (zip or sig) — use directly
        pairwise_input = signatures.join(' ')
    }

    """
    ${combine_cmd}
    sourmash scripts pairwise \\
        ${pairwise_input} \\
        -o ${prefix}_pairwise.csv \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    def args = sourmash_pairwise_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}_pairwise.csv
    """
}

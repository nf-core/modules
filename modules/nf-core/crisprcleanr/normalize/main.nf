// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRISPRCLEANR_NORMALIZE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count_file: Path,
        library_file: Path,
        min_reads: String,
        min_targeted_genes: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/normalize.R", checkIfExists: true), 'normalize.R'

    output:
    record(
        id: id,
        norm_count_file: file("*_norm_table.tsv")
    )

    script:
    def prefix = output_prefix ?: id

    """
    ./normalize.R '${count_file.name}' '${library_file.name}' '${min_reads}' '${id}' '${min_targeted_genes}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_norm_table.tsv
    """

}

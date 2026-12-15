// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HASHEDDROPS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hto_matrix: Path,
        rna_matrix: Path,
        runEmptyDrops: String,
        hasheddrops_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/HashedDrops.R", checkIfExists: true), 'HashedDrops.R'

    output:
    record(
        id: id,
        empty_drops_plot: file("*_emptyDrops.png"),
        empty_drops_csv: file("*_emptyDrops.csv"),
        empty_drops_rds: file("*_emptyDrops.rds"),
        results: file("*_results_hasheddrops.csv"),
        id_to_hash: file("*_id_to_hash.csv"),
        rds: file("*_hasheddrops.rds"),
        plot: file("*_plot_hasheddrops.png"),
        params: file("*_params_hasheddrops.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./HashedDrops.R '${hto_matrix.name}' '${rna_matrix.name}' '${runEmptyDrops}' '${prefix}' '${hasheddrops_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_emptyDrops.png
    touch ${prefix}_emptyDrops.csv
    touch ${prefix}_emptyDrops.rds
    touch ${prefix}_results_hasheddrops.csv
    touch ${prefix}_id_to_hash.csv
    touch ${prefix}_hasheddrops.rds
    touch ${prefix}_plot_hasheddrops.png
    touch ${prefix}_params_hasheddrops.csv
    """
}

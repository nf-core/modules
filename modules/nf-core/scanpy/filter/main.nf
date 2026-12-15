// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCANPY_FILTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        anndata: Path,
        min_genes: Integer,
        min_cells: Integer,
        min_counts_gene: Integer,
        min_counts_cell: Integer,
        max_mito_percentage: Integer,
        symbol_col: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/filter.py", checkIfExists: true), 'filter.py'

    output:
    record(
        id: id,
        anndata: file("*.{h5ad,zarr}"),
    )

    script:
    def prefix = output_prefix ?: "${id}_filtered"
    def output_file = anndata.name.endsWith(".zarr") ? "${prefix}.zarr" : "${prefix}.h5ad"
    if (output_file == anndata.name) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ./filter.py '${task.cpus}' '${anndata.name}' '${output_file}' '${prefix}' '${symbol_col}' '${max_mito_percentage}' '${min_counts_cell}' '${min_counts_gene}' '${min_genes}' '${min_cells}'
    """

    stub:
    def prefix = output_prefix ?: "${id}_filtered"
    def output_file = anndata.name.endsWith(".zarr") ? "${prefix}.zarr" : "${prefix}.h5ad"
    if (output_file == anndata.name) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    # These are needed to prevent errors during import of scanpy
    # when using singularity/apptainer
    export MPLCONFIGDIR=./tmp/mpl
    export NUMBA_CACHE_DIR=./tmp/numba

    if [[ "${output_file}" == *.zarr ]]; then
        mkdir -p "${output_file}"
    else
        touch "${output_file}"
    fi
    """
}

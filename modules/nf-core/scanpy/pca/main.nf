// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCANPY_PCA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        anndata: Path,
        key_added: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/pca.py", checkIfExists: true), 'pca.py'

    output:
    record(
        id: id,
        anndata: file("*.{h5ad,zarr}"),
        obsm: file("X_*.pkl"),
    )

    script:
    def prefix = output_prefix ?: "${id}_pca"
    def output_file = anndata.name.endsWith(".zarr") ? "${prefix}.zarr" : "${prefix}.h5ad"
    if (output_file == anndata.name) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ./pca.py '${task.cpus}' '${anndata.name}' '${output_file}' '${prefix}' '${key_added}'
    """

    stub:
    def prefix = output_prefix ?: "${id}_pca"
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
    touch X_${prefix}.pkl
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCANPY_HASHSOLO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        data: Path,
        cell_hashing_columns: List<String>,
        scanpy_hashsolo_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/hashsolo.py", checkIfExists: true), 'hashsolo.py'

    output:
    record(
        id: id,
        assignment: file("*_assignment_hashsolo.csv"),
        h5ad: file("*_hashsolo.h5ad"),
        params: file("*_params_hashsolo.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./hashsolo.py '${data.name}' '${cell_hashing_columns.join(' ')}' '${prefix}' '${scanpy_hashsolo_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_assignment_hashsolo.csv
    touch ${prefix}_hashsolo.h5ad
    touch ${prefix}_params_hashsolo.csv

    # Prevent failures during scanpy import
    export MPLCONFIGDIR=./tmp/mpl
    export NUMBA_CACHE_DIR=./tmp/numba
    """
}

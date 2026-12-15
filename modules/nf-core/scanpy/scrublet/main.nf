// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCANPY_SCRUBLET {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        batch_col: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/scrublet.py", checkIfExists: true), 'scrublet.py'

    output:
    record(
        id: id,
        h5ad: file("*.h5ad"),
        predictions: file("*.pkl"),
    )

    script:
    def prefix = output_prefix ?: "${id}_scrublet"
    if ("${h5ad}" == "${prefix}.h5ad") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ./scrublet.py '${task.cpus}' '${h5ad.name}' '${prefix}' '${batch_col ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: "${id}_scrublet"
    if ("${h5ad}" == "${prefix}.h5ad") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    # These are needed to prevent errors during import of scanpy
    # when using singularity/apptainer
    export MPLCONFIGDIR=./tmp/mpl
    export NUMBA_CACHE_DIR=./tmp/numba

    touch ${prefix}.h5ad
    touch ${prefix}.pkl
    """
}

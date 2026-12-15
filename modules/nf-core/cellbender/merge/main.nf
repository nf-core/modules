// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLBENDER_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        filtered: Path,
        unfiltered: Path,
        cellbender_h5: Path,
        output_layer_name: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/merge.py", checkIfExists: true), 'merge.py'

    output:
    record(
        id: id,
        h5ad: file("${prefix}.h5ad"),
    )

    script:
    prefix = output_prefix ?: id
    def output_layer = output_layer_name ?: "cellbender"
    """
    ./merge.py '${filtered}' '${unfiltered}' '${cellbender_h5}' '${output_layer}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.h5ad"
    """
}

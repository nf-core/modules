// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCVITOOLS_SCAR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        filtered: Path,
        unfiltered: Path,
        input_layer: String?,
        output_layer: String?,
        max_epochs: Integer?,
        n_batch: Integer?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/scar.py", checkIfExists: true), 'scar.py'

    output:
    record(
        id: id,
        h5ad: file("*.h5ad"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./scar.py '${task.cpus}' '${filtered.name}' '${unfiltered.name}' '${input_layer ?: 'X'}' '${output_layer ?: 'scar'}' '${max_epochs ? "${max_epochs}" : ''}' '${n_batch ?: 1}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.h5ad"
    """
}

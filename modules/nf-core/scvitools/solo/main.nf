// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCVITOOLS_SOLO {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        batch_key: String?,
        max_epochs: Integer?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/solo.py", checkIfExists: true), 'solo.py'

    output:
    record(
        id: id,
        h5ad: file("*.h5ad"),
        predictions: file("*.pkl"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./solo.py '${task.cpus}' '${task.accelerator ? 'true' : 'false'}' '${batch_key ?: ''}' '${max_epochs ? "${max_epochs}" : ''}' '${h5ad.name}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=./tmp

    touch ${prefix}.h5ad
    touch ${prefix}.pkl
    """
}

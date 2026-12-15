// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DOUBLETDETECTION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/run_doubletdetection.py", checkIfExists: true), 'run_doubletdetection.py'

    output:
    record(
        id: id,
        h5ad: file("*.h5ad"),
        predictions: file("*.pkl"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./run_doubletdetection.py '${h5ad.name}' '${task.cpus}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.h5ad
    touch ${prefix}.pkl
    """
}

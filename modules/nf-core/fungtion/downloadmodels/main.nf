// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUNGTION_DOWNLOADMODELS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    output:
    record(
        models: file("models")
    )

    script:
    """
    fungtion setup-models --model-dir models
    """

    stub:
    """
    mkdir -p models
    touch models/esm1b_t33_650M_UR50S.pt
    """
}

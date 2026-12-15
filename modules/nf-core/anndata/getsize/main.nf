// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNDATA_GETSIZE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        size_type: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/getsize.py", checkIfExists: true), 'getsize.py'

    output:
    record(
        id: id,
        size: file("*.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./getsize.py '${h5ad.name}' '${size_type}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}

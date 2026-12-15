// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNDATA_BARCODES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        barcodes: Path,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/barcodes.py", checkIfExists: true), 'barcodes.py'

    output:
    record(
        id: id,
        h5ad: file("*.h5ad"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./barcodes.py '${barcodes.name}' '${h5ad.name}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.h5ad
    """
}

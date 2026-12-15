// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNDATA_CONVERT {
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
    stageAs file("${moduleDir}/scripts/convert.R", checkIfExists: true), 'convert.R'

    output:
    record(
        id: id,
        seurat: file("${prefix}.seurat.rds"),
        sce: file("${prefix}.sce.rds"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./convert.R '${h5ad.name}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.seurat.rds
    touch ${prefix}.sce.rds
    """
}

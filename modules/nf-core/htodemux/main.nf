// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HTODEMUX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seurat_object: Path,
        assay: String,
        htodemux_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/HTODemux.R", checkIfExists: true), 'HTODemux.R'

    output:
    record(
        id: id,
        params: file("*_params_htodemux.csv"),
        assignment: file("*_assignment_htodemux.csv"),
        classification: file("*_classification_htodemux.csv"),
        rds: file("*_htodemux.rds"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./HTODemux.R '${seurat_object.name}' '${assay}' '${prefix}' '${htodemux_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_params_htodemux.csv
    touch ${prefix}_assignment_htodemux.csv
    touch ${prefix}_classification_htodemux.csv
    touch ${prefix}_htodemux.rds
    """
}

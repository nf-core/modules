// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MULTISEQDEMUX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seurat_object: Path,
        assay: String,
        multiseqdemux_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/MultiSeqDemux.R", checkIfExists: true), 'MultiSeqDemux.R'

    output:
    record(
        id: id,
        params: file("*_params_multiseqdemux.csv"),
        results: file("*_res_multiseqdemux.csv"),
        rds: file("*_multiseqdemux.rds"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./MultiSeqDemux.R '${seurat_object.name}' '${assay}' '${multiseqdemux_args ?: ''}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_params_multiseqdemux.csv
    touch ${prefix}_res_multiseqdemux.csv
    touch ${prefix}_multiseqdemux.rds
    """
}

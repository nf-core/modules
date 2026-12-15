// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_MKGTF {
    tag id
    label 'process_low'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        gtf: Path,
        cellranger_mkgtf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("${prefix}.gtf"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKGTF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_mkgtf_args ?: ''
    prefix = output_prefix ?: "${id}.filtered"
    if ("${gtf}" == "${prefix}.gtf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    cellranger \\
        mkgtf \\
        ${gtf} \\
        ${prefix}.gtf \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKGTF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: "${id}.filtered"
    if ("${gtf}" == "${prefix}.gtf") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.gtf
    """
}

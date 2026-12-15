// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERARC_MKGTF {
    tag id
    label 'process_low'

    container "quay.io/nf-core/cellranger-arc:2.0.2"

    input:
    record(
        id: String,
        gtf: Path,
        cellrangerarc_mkgtf_args: String?,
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
        error("CELLRANGERARC_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellrangerarc_mkgtf_args ?: ''
    prefix = output_prefix ?: "${id}.filtered"
    """
    cellranger-arc \\
        mkgtf \\
        ${gtf} \\
        ${prefix}.gtf \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERARC_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: "${id}.filtered"
    """
    touch ${prefix}.gtf
    """
}

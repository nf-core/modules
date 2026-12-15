// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPCELL_MESMER {
    tag id
    label 'process_high'

    container "quay.io/nf-core/deepcell_mesmer:0.4.1_noentry"

    input:
    record(
        id: String,
        img: Path,
        membrane_img: Path?,
        deepcell_mesmer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mask: file("*.tif"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPCELL_MESMER module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepcell_mesmer_args ?: ''
    def prefix = output_prefix ?: id
    def membrane_command = membrane_img ? "--membrane-image ${membrane_img}" : ""

    """
    python /usr/src/app/run_app.py mesmer \\
        --squeeze \\
        --nuclear-image ${img} \\
        --output-directory . \\
        --output-name ${prefix}.tif \\
        ${membrane_command} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPCELL_MESMER module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tif
    """
}

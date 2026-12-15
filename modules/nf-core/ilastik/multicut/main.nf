// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ILASTIK_MULTICUT {
    tag id
    label 'process_low'

    container "docker.io/biocontainers/ilastik:1.4.0_cv1"

    input:
    record(
        id: String,
        h5: Path,
        probs: Path,
        ilp: Path,
        ilastik_multicut_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mask: file("*.tiff"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("ILASTIK_MULTICUT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = ilastik_multicut_args ?: ''
    def prefix = output_prefix ?: id

    """
    export MPLCONFIGDIR=\$PWD
    export XDG_CACHE_HOME=\$PWD/.cache

    /opt/ilastik-1.4.0-Linux/run_ilastik.sh \\
        --headless \\
        --readonly 1 \\
        --project=${ilp} \\
        --raw_data=${h5} \\
        --probabilities=${probs} \\
        --export_source="Multicut Segmentation" \\
        --output_filename_format=${prefix}.tiff \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("ILASTIK_MULTICUT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tiff
    """
}

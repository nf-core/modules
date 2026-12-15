// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ILASTIK_PIXELCLASSIFICATION {
    tag id
    label 'process_single'

    container "docker.io/biocontainers/ilastik:1.4.0_cv1"

    input:
    record(
        id: String,
        input_img: Path,
        ilp: Path,
        output_format: String,
        export_source: String,
        ilastik_pixelclassification_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${output_format}"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("ILASTIK_PIXELCLASSIFICATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = ilastik_pixelclassification_args ?: ''
    def prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$PWD
    export XDG_CACHE_HOME=\$PWD/.cache

    /opt/ilastik-1.4.0-Linux/run_ilastik.sh \\
        --headless \\
        --readonly 1 \\
        --project=${ilp} \\
        --output_filename_format=${prefix}.${output_format} \\
        --export_source=${export_source} \\
        ${args} \\
        ${input_img}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("ILASTIK_PIXELCLASSIFICATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${output_format}
    """
}

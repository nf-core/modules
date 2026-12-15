// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XENIUMRANGER_RENAME {
    tag id
    label 'process_high'

    container "quay.io/nf-core/xeniumranger:4.0"

    input:
    record(
        id: String,
        xenium_bundle: Path,
        region_name: String,
        cassette_name: String,
        xeniumranger_rename_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs xenium_bundle, "bundle/"

    output:
    record(
        id: id,
        outs: file(prefix, type: 'dir'),
    )

    script:

    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("XENIUMRANGER_RENAME module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = xeniumranger_rename_args ?: ""
    prefix = output_prefix ?: id

    """
    rm -rf "${prefix}"

    xeniumranger rename \\
        --id="XENIUMRANGER_RENAME" \\
        --xenium-bundle="${xenium_bundle}" \\
        --region-name="${region_name}" \\
        --cassette-name="${cassette_name}" \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}

    mv XENIUMRANGER_RENAME/outs "${prefix}"
    """

    stub:

    prefix = output_prefix ?: id

    """
    mkdir -p "${prefix}"
    touch "${prefix}/experiment.xenium"
    """
}

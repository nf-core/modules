// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XENIUMRANGER_RESEGMENT {
    tag id
    label 'process_high'

    container "quay.io/nf-core/xeniumranger:4.0"

    input:
    record(
        id: String,
        xenium_bundle: Path,
        xeniumranger_resegment_args: String?,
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
        error("XENIUMRANGER_RESEGMENT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    prefix = output_prefix ?: id
    def args = xeniumranger_resegment_args ?: ""

    """
    xeniumranger resegment \\
        --id="XENIUMRANGER_RESEGMENT" \\
        --xenium-bundle="${xenium_bundle}" \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}

    rm -rf "${prefix}"
    mv XENIUMRANGER_RESEGMENT/outs "${prefix}"
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p "${prefix}"
    touch "${prefix}/experiment.xenium"
    """
}

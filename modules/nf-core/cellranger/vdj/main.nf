// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_VDJ {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        reads: Set<Path>,
        reference: Path,
        cellranger_vdj_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outs: files("**/outs/**"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_VDJ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_vdj_args ?: ''
    def prefix = output_prefix ?: id
    def reference_name = reference.name
    """
    cellranger \\
        vdj \\
        --id='${prefix}' \\
        --fastqs=. \\
        --reference=${reference_name} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_VDJ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id
    """
    mkdir -p "${prefix}/outs/"
    touch ${prefix}/outs/fake_file.txt
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_COUNT {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        reads: List<Path>,
        reference: Path,
        cellranger_count_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, "fastq_???/*"
    stageAs file("${moduleDir}/scripts/cellranger_count.py", checkIfExists: true), 'cellranger_count.py'

    output:
    record(
        id: id,
        outs: files("**/outs/**"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_count_args ?: ''
    prefix = output_prefix ?: id
    """
    ./cellranger_count.py '${id}' '${prefix}' '${reference.name}' '${task.cpus}' '${task.memory.toGiga()}' '${args}'
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    """
    mkdir -p "${prefix}/outs/"
    echo "${prefix}" > ${prefix}/outs/fake_file.txt
    """
}

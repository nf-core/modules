// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_MKREF {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        reference_name: String,
        cellranger_mkref_args: String?
    )

    output:
    record(
        id: id,
        reference: file(reference_name, type: 'dir'),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_mkref_args ?: ''
    // --localcores is passed to the martian runtime and specifies the number of allocated jobs
    // --nthreads is passed to the STAR index generation.
    // see also https://github.com/nf-core/scrnaseq/issues/329
    """
    cellranger \\
        mkref \\
        --genome=${reference_name} \\
        --fasta=${fasta} \\
        --genes=${gtf} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        --nthreads=${task.cpus} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    mkdir ${reference_name}
    touch ${reference_name}/empty_file
    """
}

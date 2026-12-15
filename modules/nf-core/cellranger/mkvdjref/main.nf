// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_MKVDJREF {
    tag "${fasta}"
    label 'process_high'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        fasta: Path?,
        gtf: Path?,
        seqs: Path?,
        reference_name: String,
        cellranger_mkvdjref_args: String?
    )

    output:
    record(
        id: id,
        reference: file(reference_name, type: 'dir'),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MKVDJREF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellranger_mkvdjref_args ?: ''
    def gtf_in = gtf ? "--genes ${gtf}" : ""
    def fasta_in = fasta ? "--fasta ${fasta}" : ""
    def seqs_in = seqs ? "--seqs ${seqs}" : ""

    """
    cellranger \\
        mkvdjref \\
        --genome=${reference_name} \\
        ${gtf_in} \\
        ${fasta_in} \\
        ${seqs_in} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    """
    mkdir ${reference_name}
    mkdir ${reference_name}/fasta
    echo stub > ${reference_name}/fasta/regions.fa
    echo stub > ${reference_name}/reference.json
    """
}

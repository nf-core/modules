// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERATAC_MKREF {
    tag "${reference_config}"
    label 'process_medium'

    container "quay.io/nf-core/cellranger-atac:2.1.0"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        motifs: Path,
        reference_config: Path,
        reference_name: String,
        cellrangeratac_mkref_args: String?
    )

    output:
    record(
        id: id,
        reference: file(reference_name, type: 'dir'),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERATAC_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellrangeratac_mkref_args ?: ''
    """
    cellranger-atac \\
        mkref \\
        --config=${reference_config} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERATAC_MKREF module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    mkdir -p "${reference_name}/"
    mkdir -p "${reference_name}/fasta/"
    touch ${reference_name}/fasta/genome.fa{,.amb,.ann,.bwt,.fai,.pac,.sa}

    mkdir -p "${reference_name}/genes/"
    echo | gzip > "${reference_name}/genes/genes.gtf.gz"

    mkdir -p "${reference_name}/regions/"
    touch ${reference_name}/regions/{motifs.pfm,transcripts.bed,tss.bed}
    """
}

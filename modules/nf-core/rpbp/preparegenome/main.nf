// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_PREPAREGENOME {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        rpbp_preparegenome_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/prepare_rpbp_genome.py", checkIfExists: true), 'prepare_rpbp_genome.py'

    output:
    record(
        id: id,
        transcript_bed: file("${prefix}.annotated.bed.gz"),
        orfs_genomic_bed: file("${prefix}.orfs-genomic.annotated.bed.gz"),
        orfs_exons_bed: file("${prefix}.orfs-exons.annotated.bed.gz"),
        orfs_labels: file("${prefix}.orfs-labels.annotated.tab.gz"),
    )

    script:
    def args = rpbp_preparegenome_args ?: ''
    prefix = output_prefix ?: id
    """
    ./prepare_rpbp_genome.py '${prefix}' '${fasta.name}' '${gtf.name}' '${args}' '${task.cpus}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.annotated.bed.gz
    echo "" | gzip > ${prefix}.orfs-genomic.annotated.bed.gz
    echo "" | gzip > ${prefix}.orfs-exons.annotated.bed.gz
    echo "" | gzip > ${prefix}.orfs-labels.annotated.tab.gz
    """
}

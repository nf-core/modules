// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISOSEQ_GROUPDEDUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        isoseq_groupdedup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.dedup.bam"),
        pbi: file("*.dedup.bam.pbi"),
        fasta: file("*.dedup.fasta.gz"),
    )

    script:
    def args = isoseq_groupdedup_args ?: ''
    def prefix = output_prefix ?: id
    """
    isoseq \\
        groupdedup \\
        -j ${task.cpus} \\
        ${args} \\
        ${bam} \\
        ${prefix}.dedup.bam

    gzip ${prefix}.dedup.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dedup.bam
    touch ${prefix}.dedup.bam.pbi
    echo "" | gzip > ${prefix}.dedup.fasta.gz
    """
}

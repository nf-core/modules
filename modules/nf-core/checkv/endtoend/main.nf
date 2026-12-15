// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKV_ENDTOEND {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        checkv_endtoend_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        quality_summary: file("${prefix}/quality_summary.tsv"),
        completeness: file("${prefix}/completeness.tsv"),
        contamination: file("${prefix}/contamination.tsv"),
        complete_genomes: file("${prefix}/complete_genomes.tsv"),
        proviruses: file("${prefix}/proviruses.fna"),
        viruses: file("${prefix}/viruses.fna"),
    )

    script:
    def args = checkv_endtoend_args ?: ''
    prefix = output_prefix ?: id

    """
    checkv \\
        end_to_end \\
        ${args} \\
        -t ${task.cpus} \\
        -d ${db} \\
        ${fasta} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}/quality_summary.tsv
    touch ${prefix}/completeness.tsv
    touch ${prefix}/contamination.tsv
    touch ${prefix}/complete_genomes.tsv
    touch ${prefix}/proviruses.fna
    touch ${prefix}/viruses.fna
    """
}

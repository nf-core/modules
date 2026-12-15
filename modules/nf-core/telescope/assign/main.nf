// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TELESCOPE_ASSIGN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        gtf: Path,
        telescope_assign_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("*{updated,other}.bam", optional: true), // only for --updated_sam
        sam: files("*{updated,other}.sam", optional: true), // only for --updated_sam
        tsv: files("*.tsv", optional: true), // for when there's no alignments
        log: file("*.log", optional: true),
    )

    script:
    def args = telescope_assign_args ?: ''

    """
    echo -n "" > telescope.log

    telescope \\
        assign \\
        ${bam} \\
        ${gtf} \\
        ${args} \\
        > telescope.log 2>&1
    """

    stub:
    def args = telescope_assign_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}-updated.bam
    touch ${prefix}-other.bam
    touch ${prefix}-updated.sam
    touch ${prefix}-other.sam
    touch ${prefix}-telescope_report.tsv
    """
}

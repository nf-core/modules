// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_JUNCTIONANNOTATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_junctionannotation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xls: file("*.xls"),
        rscript: file("*.r"),
        log: file("*.log"),
        bed: file("*.junction.bed", optional: true),
        interact_bed: file("*.Interact.bed", optional: true),
        pdf: file("*junction.pdf", optional: true),
        events_pdf: file("*events.pdf", optional: true),
    )

    script:
    def args = rseqc_junctionannotation_args ?: ''
    def prefix = output_prefix ?: id
    """
    junction_annotation.py \\
        -i ${bam} \\
        -r ${bed} \\
        -o ${prefix} \\
        ${args} \\
        2>| >(grep -v 'E::idx_find_and_load' | tee ${prefix}.junction_annotation.log >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.junction.xls
    touch ${prefix}.junction_plot.r
    touch ${prefix}.junction_annotation.log
    touch ${prefix}.junction.bed
    touch ${prefix}.Interact.bed
    touch ${prefix}.junction.pdf
    touch ${prefix}.events.pdf
    """
}

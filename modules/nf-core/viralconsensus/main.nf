// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIRALCONSENSUS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        primer_bed: Path?,
        save_pos_counts: Boolean,
        save_ins_counts: Boolean,
        viralconsensus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.consensus.fa"),
        pos_counts: file("*.pos_counts.tsv", optional: true),
        ins_counts: file("*.ins_counts.json", optional: true),
    )

    script:
    def args = viralconsensus_args ?: ''
    def prefix = output_prefix ?: id
    def primer_arg = primer_bed ? "-p ${primer_bed}" : ''
    def pos_counts_arg = save_pos_counts ? "-op ${prefix}.pos_counts.tsv" : ''
    def ins_counts_arg = save_ins_counts ? "-oi ${prefix}.ins_counts.json" : ''
    """
    viral_consensus \\
        -i ${bam} \\
        -r ${fasta} \\
        -o ${prefix}.consensus.fa \\
        ${primer_arg} \\
        ${pos_counts_arg} \\
        ${ins_counts_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def touch_pos_counts = save_pos_counts ? "touch ${prefix}.pos_counts.tsv" : ''
    def touch_ins_counts = save_ins_counts ? "touch ${prefix}.ins_counts.json" : ''
    """
    touch ${prefix}.consensus.fa
    ${touch_pos_counts}
    ${touch_ins_counts}
    """
}

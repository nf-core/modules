// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VRHYME_VRHYME {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path,
        vrhyme_vrhyme_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bins: file("vRhyme_best_bins_fasta", type: 'dir'),
        membership: file("**/vRhyme_best_bins.*.membership.tsv"),
        summary: file("**/vRhyme_best_bins.*.summary.tsv"),
    )

    script:
    def args = vrhyme_vrhyme_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_input = "${fasta}".replaceAll(/\.gz$/, '')
    def gunzip = fasta.extension == "gz" ? "gunzip -c ${fasta} > ${fasta_input}" : ""
    def cleanup = fasta.extension == "gz" ? "rm ${fasta_input}" : ""
    """
    ${gunzip}

    vRhyme \\
        -i ${fasta_input} \\
        -r ${reads.join(' ')} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${args}

    mv ${prefix}/vRhyme_best_bins_fasta/ vRhyme_best_bins_fasta

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/vRhyme_best_bins.19.membership.tsv
    touch ${prefix}/vRhyme_best_bins.19.summary.tsv
    mkdir -p vRhyme_best_bins_fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_1.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_10.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_11.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_12.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_13.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_14.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_2.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_3.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_4.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_5.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_6.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_7.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_8.fasta
    touch vRhyme_best_bins_fasta/vRhyme_bin_9.fasta
    """
}

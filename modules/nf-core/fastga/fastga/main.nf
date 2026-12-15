// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTGA_FASTGA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta1: Path,
        fasta2: Path?,
        output_format: String,
        fastga_fastga_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        paf: file("*.paf", optional: true),
        psl: file("*.psl", optional: true),
        onealn: file("*.1aln", optional: true),
        onegdb: files("*.1gdb", optional: true),
        gix: files("*.gix", optional: true),
    )

    script:
    def args = fastga_fastga_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_input = fasta2 ? "${fasta1} ${fasta2}" : "${fasta1}"
    def output_arg = ""
    def fmt_arg = ""
    def valid_paf_formats = ["paf", "pafx", "pafm", "pafxS", "pafxs", "pafmS", "pafms"]
    if (output_format in valid_paf_formats) {
        fmt_arg = "-${output_format}"
        output_arg = "> ${prefix}.paf"
    }
    else if (output_format == "psl") {
        fmt_arg = "-psl"
        output_arg = "> ${prefix}.psl"
    }
    else if (output_format == "1aln") {
        output_arg = "-1:${prefix}.1aln"
    }
    else {
        error("Unsupported output format: ${output_format}")
    }
    """
    FastGA \\
        -T${task.cpus} \\
        -v \\
        ${args} \\
        ${fmt_arg} \\
        ${fasta_input} \\
        ${output_arg} \\
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.paf
    touch ${prefix}.psl
    touch ${prefix}.1aln
    """
}

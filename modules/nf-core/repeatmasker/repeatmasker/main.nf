// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REPEATMASKER_REPEATMASKER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        lib: Path?,
        repeatmasker_repeatmasker_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        masked: file("${prefix}.masked"),
        out: file("${prefix}.out"),
        tbl: file("${prefix}.tbl"),
        gff: file("${prefix}.gff", optional: true),
    )

    script:
    def args = repeatmasker_repeatmasker_args ?: ''
    prefix = output_prefix ?: id
    def lib_arg = lib ? "-lib ${lib}" : ''

    def out_fasta = fasta.name.endsWith('.gz') ? fasta.baseName : fasta.name
    def fasta_gz_cmd = fasta.name.endsWith('.gz') ? "gunzip -c ${fasta} > ${out_fasta}" : ""

    """
    ${fasta_gz_cmd}
    RepeatMasker \\
        ${lib_arg} \\
        -pa ${task.cpus} \\
        -dir ${prefix} \\
        ${args} \\
        ${out_fasta}

    mv ${prefix}/${out_fasta}.masked  ${prefix}.masked
    mv ${prefix}/${out_fasta}.out     ${prefix}.out
    mv ${prefix}/${out_fasta}.tbl     ${prefix}.tbl
    mv ${prefix}/${out_fasta}.out.gff ${prefix}.gff       || echo "GFF is not produced"
    """

    stub:
    prefix = output_prefix ?: id
    def args = repeatmasker_repeatmasker_args ?: ''
    def touch_gff = args.contains('-gff') ? "touch ${prefix}.gff" : ''

    """
    touch ${prefix}.masked
    touch ${prefix}.out
    touch ${prefix}.tbl
    ${touch_gff}
    """
}

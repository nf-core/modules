// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process YAHS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fai: Path,
        hic_map: Path,
        agp: Path?,
        yahs_args: String?,
        output_prefix: String?
    )

    output:
    // note: typo in yahs file outputs - it writes "inital", not "initial"
    record(
        id: id,
        scaffolds_fasta: file("${prefix}_scaffolds_final.fa", optional: true),
        scaffolds_agp: file("${prefix}_scaffolds_final.agp", optional: true),
        initial_break_agp: files("${prefix}_{inital,no}_break*.agp", optional: true),
        round_agp: files("${prefix}_r*_*.agp", optional: true),
        binary: file("${prefix}.bin"),
        log: file("${prefix}.log"),
    )

    script:
    def args = yahs_args ?: ''
    prefix = output_prefix ?: id
    def agp_input = agp ? "-a ${agp}" : ""
    """
    yahs \\
        -o ${prefix} \\
        ${agp_input} \\
        ${args} \\
        ${fasta} \\
        ${hic_map} \\
        2>| >( tee ${prefix}.log >&2 )
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_scaffolds_final.fa
    touch ${prefix}_scaffolds_final.agp
    touch ${prefix}_inital_break_01.agp
    touch ${prefix}_no_break.agp
    touch ${prefix}_r01.agp
    touch ${prefix}_r01_break.agp
    touch ${prefix}.bin
    touch ${prefix}.log
    """
}

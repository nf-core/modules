// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_DMR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedmethyl_a: Path,
        bedmethyl_a_tbi: Path,
        bedmethyl_b: Path,
        bedmethyl_b_tbi: Path,
        regions_bed: Path?,
        fasta: Path,
        fai: Path?,
        modkit_dmr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
        log: file("*.log"),
    )

    script:
    def args = modkit_dmr_args ?: ''
    def prefix = output_prefix ?: id
    def regions = regions_bed ? "-r ${regions_bed}" : ''
    // fai is never referenced directly -- modkit dmr pair has no --fai flag and looks for
    // <fasta>.fai next to --ref itself. Declaring it as an input only stages it alongside
    // fasta so modkit finds and reuses it instead of building one from scratch, which for a
    // multi-GB genome is a real, repeated cost across every task invocation. Confirmed by
    // direct testing: with no .fai present, modkit dmr pair creates one; with one already
    // staged next to fasta, it's read (unmodified mtime) rather than rebuilt.
    """
    modkit \\
        dmr pair \\
        -a ${bedmethyl_a} \\
        -b ${bedmethyl_b} \\
        ${regions} \\
        --ref ${fasta} \\
        -o ${prefix}.bed \\
        --log-filepath ${prefix}.log \\
        -t ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    touch ${prefix}.log
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRGT_PLOT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        vcf: Path,
        tbi: Path,
        fasta: Path,
        fai: Path,
        repeats: Path,
        repeat_id: String,
        trgt_plot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        plot: file("*.{png,pdf,svg}"),
    )

    script:
    def args = trgt_plot_args ?: ''
    def prefix = output_prefix ?: "${id}_${repeat_id}"
    // If user didn't specify an output path, plot to PNG
    def output_arg = args.contains("--image") || args.contains("-o") ? "" : "--image ${prefix}.png"

    """
    trgt plot \\
        ${args} \\
        --genome ${fasta} \\
        --repeats ${repeats} \\
        --spanning-reads ${bam} \\
        --vcf ${vcf} \\
        --repeat-id ${repeat_id} \\
        ${output_arg}
    """

    stub:
    def prefix = output_prefix ?: "${id}_${repeat_id}"
    """
    touch ${prefix}.png
    """
}

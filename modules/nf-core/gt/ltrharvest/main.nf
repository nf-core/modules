// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GT_LTRHARVEST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index: Path,
        gt_ltrharvest_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tabout: file("*.tabout", optional: true),
        gff3: file("*.gff3", optional: true),
        fasta: file(out_name, optional: true),
        inner_fasta: file(outinner_name, optional: true)
    )

    script:
    def args        = gt_ltrharvest_args            ?: ''
    def prefix      = output_prefix                 ?: id
    def extension   = args.contains("-tabout no")   ? "gff3" : "tabout"
    out_name        = (args.tokenize('-').find { arg_it -> arg_it ==~ /.*out .*\.(fa|fsa|fasta).*/ } ?: 'out.fasta').replace('out ', '').trim()
    outinner_name   = (args.tokenize('-').find { arg_it -> arg_it ==~ /.*outinner .*\.(fa|fsa|fasta).*/ } ?: 'outinner.fasta').replace('outinner ', '').trim()
    """
    gt \\
        ltrharvest \\
        -index ${index}/suffixerator \\
        ${args} \\
        > ${prefix}.${extension}
    """

    stub:
    def args        = gt_ltrharvest_args            ?: ''
    def prefix      = output_prefix                 ?: id
    def extension   = args.contains("-tabout no")   ? "gff3"                        : "tabout"

    out_name        = (args.tokenize('-').find { arg_it -> arg_it ==~ /.*out .*\.(fa|fsa|fasta).*/ } ?: 'out.fasta').replace('out ', '').trim()
    outinner_name   = (args.tokenize('-').find { arg_it -> arg_it ==~ /.*outinner .*\.(fa|fsa|fasta).*/ } ?: 'outinner.fasta').replace('outinner ', '').trim()

    def touch_out   = args.contains("-out")         ? "touch ${out_name}"           : ''
    def touch_inner = args.contains("-outinner")    ? "touch ${outinner_name}"      : ''
    """
    touch "${prefix}.${extension}"
    ${touch_out}
    ${touch_inner}
    """
}

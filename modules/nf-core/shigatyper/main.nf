// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHIGATYPER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        shigatyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        hits: file("${prefix}-hits.tsv", optional: true),
    )

    script:
    def args = shigatyper_args ?: ''
    prefix = output_prefix ?: id

    if (single_end) {
        """
        shigatyper \\
            ${args} \\
            --SE ${reads.join(' ')} \\
            --name ${prefix}
        """
    }
    else {
        """
        shigatyper \\
            ${args} \\
            --R1 ${reads[0]} \\
            --R2 ${reads[1]} \\
            --name ${prefix}
        """
    }

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

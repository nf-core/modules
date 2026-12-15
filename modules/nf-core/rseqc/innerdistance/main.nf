// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_INNERDISTANCE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_innerdistance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        distance: file("*distance.txt", optional: true),
        freq: file("*freq.txt", optional: true),
        mean: file("*mean.txt", optional: true),
        pdf: file("*.pdf", optional: true),
        rscript: file("*.r", optional: true),
    )

    script:
    def args = rseqc_innerdistance_args ?: ''
    def prefix = output_prefix ?: id
    if (!single_end) {
        """
        inner_distance.py \\
            -i ${bam} \\
            -r ${bed} \\
            -o ${prefix} \\
            ${args} \\
            > stdout.txt
        head -n 2 stdout.txt > ${prefix}.inner_distance_mean.txt
        """
    }
    else {
        """
        echo "inner_distance.py doesn't support single-end data" > ${prefix}.inner_distance.txt
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.inner_distance.txt
    touch ${prefix}.inner_distance_freq.txt
    touch ${prefix}.inner_distance_mean.txt
    touch ${prefix}.inner_distance_plot.pdf
    touch ${prefix}.inner_distance_plot.r
    """
}

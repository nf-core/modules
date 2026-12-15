// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_GENOMECOV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        sizes: Path?,
        scale: Float,
        extension: String,
        sort: Boolean,
        bedtools_genomecov_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genomecov: file("*.${extension}"),
    )

    script:
    def args = bedtools_genomecov_args ?: ''
    def args_list = args.tokenize()
    def scale_flag = scale > 0 && scale != 1 ? " -scale ${scale}" : ""
    def bg = !args_list.contains('-bg') && (scale > 0 && scale != 1) ? " -bg" : ""
    // Sorts output file by chromosome and position using additional options for performance and consistency
    // See https://www.biostars.org/p/66927/ for further details
    def buffer = task.memory ? "--buffer-size=${task.memory.toGiga().intdiv(2)}G" : ''
    def sort_cmd = sort ? "| LC_ALL=C sort --parallel=${task.cpus} ${buffer} -k1,1 -k2,2n" : ''

    def prefix = output_prefix ?: id
    if (intervals.name =~ /\.bam/) {
        """
        bedtools \\
            genomecov \\
            -ibam ${intervals} \\
            ${args}${scale_flag}${bg} \\
            ${sort_cmd} \\
            > ${prefix}.${extension}
        """
    }
    else {
        """
        bedtools \\
            genomecov \\
            -i ${intervals} \\
            -g ${sizes} \\
            ${args}${scale_flag}${bg} \\
            ${sort_cmd} \\
            > ${prefix}.${extension}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch  ${prefix}.${extension}
    """
}

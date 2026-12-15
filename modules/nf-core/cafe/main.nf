// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CAFE {
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        tree: Path,
        cafe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cafe: file(prefix, type: 'dir'),
        cafe_base_count: file("${prefix}/*_count.tab"),
        cafe_significant_trees: file("${prefix}/*.tre"),
        cafe_report: file("${prefix}/*_report.cafe"),
        cafe_results: files("${prefix}/*results.txt"),
    )

    script:
    def args = cafe_args ?: ''
    prefix = output_prefix ?: id
    """
    tr '\\r' '\\n' < ${infile} > infile.txt
    tr '\\r' '\\n' < ${tree} > treefile.txt
    cafe5 \\
        -i infile.txt \\
        -t treefile.txt \\
        ${args} \\
        --cores ${task.cpus} \\
        -o ${prefix}
    """

    stub:
    def args = cafe_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}
    touch ${prefix}/*_count.tab
    touch ${prefix}/*.tre
    touch ${prefix}/*_report.cafe
    touch ${prefix}/*results.txt
    """
}

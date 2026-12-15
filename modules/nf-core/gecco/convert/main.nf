// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GECCO_CONVERT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        clusters: Path,
        gbk: Set<Path>,
        mode: String,
        format: String,
        gecco_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("${prefix}/*.gff", optional: true),
        bigslice: file("${prefix}/*.region*.gbk", optional: true),
        faa: file("${prefix}/*.faa", optional: true),
        fna: file("${prefix}/*.fna", optional: true),
    )

    script:
    def args = gecco_convert_args ?: ''
    prefix = output_prefix ?: id
    """
    gecco \\
        convert \\
        ${args} \\
        --jobs ${task.cpus} \\
        ${mode} \\
        --input-dir ./ \\
        --format ${format} \\
        --output ${prefix}
    """

    stub:
    def args = gecco_convert_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}
    touch ${prefix}/${prefix}.gff
    """
}

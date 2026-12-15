// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_BEDMETHYLTOBIGWIG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedmethyl: Path,
        chromsizes: Path,
        modcodes: List<String>,
        modkit_bedmethyltobigwig_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bw: file("*.bw"),
    )

    script:
    def args = modkit_bedmethyltobigwig_args ?: ''
    def prefix = output_prefix ?: id
    def mods = modcodes.join(',')
    def input_cmd = bedmethyl.name.endsWith('.gz') ? "gzip -cd" : "cat"
    """
    ${input_cmd} ${bedmethyl} |\\
        modkit bedmethyl tobigwig \\
        ${args} \\
        --nthreads ${task.cpus} \\
        --sizes ${chromsizes} \\
        --mod-codes ${mods} \\
        - \\
        ${prefix}.bw
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bw
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMTOOLS_SPLIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bamtools_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("*.bam"),
    )

    script:
    def args = bamtools_split_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = bam.collect { bam_file -> "-in ${bam_file}" }.join(' ')
    """
    bamtools \\
        merge \\
        ${input_list} \\
        | bamtools \\
            split \\
            -stub ${prefix} \\
            ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.split1.bam
    touch ${prefix}.unmapped.bam
    """
}

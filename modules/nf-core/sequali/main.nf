// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQUALI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        sequali_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
        json: file("*.json"),
    )

    script:
    def args = sequali_args ?: ''
    def prefix = output_prefix ?: id
    def read_1_bam = reads.size() == 1 ? reads.join(' ') : "${reads[0]}"
    def read_2 = reads.size() == 2 ? "${reads[1]}" : ""

    """
    sequali \\
        ${args} \\
        -t ${task.cpus} \\
        --html ${prefix}.html \\
        --json ${prefix}.json \\
        ${read_1_bam} \\
        ${read_2}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.html
    touch ${prefix}.json
    """
}

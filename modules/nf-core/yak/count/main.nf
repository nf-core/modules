// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process YAK_COUNT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq: List<Path>,
        yak_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        yak: file("*.yak"),
    )

    script:
    def args = yak_count_args ?: ''
    def prefix = output_prefix ?: id
    input_command = single_end ? fastq.join(' ') : "<(zcat ${fastq.join(' ')}) <(zcat ${fastq.join(' ')})"
    """
    yak \\
        count \\
        ${args} \\
        -t${task.cpus} \\
        -o ${prefix}.yak \\
        ${input_command}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.yak
    """
}

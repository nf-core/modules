// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYLPH_PROFILE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        database: Path,
        sylph_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profile_out: file('*.tsv'),
    )

    script:
    def args = sylph_profile_args ?: ''
    def prefix = output_prefix ?: id
    def input = single_end ? "-r ${reads.join(' ')}" : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    sylph profile \\
        -t ${task.cpus} \\
        ${args} \\
        ${database}\\
        ${input} \\
        -o ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRBIOHEADERS_COMBINE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        metadata: Path,
        sequence: Path,
        fairbioheaders_combine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sequence: file("${prefix}.${extension}"),
    )

    script:
    def args = fairbioheaders_combine_args ?: ''
    prefix = output_prefix ?: id
    def tokens = sequence.name.tokenize('.')
    extension = sequence.extension in ['gz', 'bgz'] && tokens.size() > 1 ? "${tokens[tokens.size() - 2]}.${tokens.last()}" : "${tokens.last()}"
    """
    bioheaders \\
        combine \\
        ${args} \\
        --output "${prefix}.${extension}" \\
        ${metadata} \\
        ${sequence}
    """

    stub:
    prefix = output_prefix ?: id
    def tokens = sequence.name.tokenize('.')
    extension = sequence.extension in ['gz', 'bgz'] && tokens.size() > 1 ? "${tokens[tokens.size() - 2]}.${tokens.last()}" : "${tokens.last()}"
    def create = sequence.extension in ['gz', 'bgz'] ? "echo '' | gzip >" : 'touch'
    """
    ${create} "${prefix}.${extension}"
    """
}

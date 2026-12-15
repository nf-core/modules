// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_SANA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        seqkit_sana_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("${prefix}${extension}"),
        log: file("${prefix}.log"),
    )

    script:
    def args = seqkit_sana_args ?: ''
    prefix = output_prefix ?: id
    extension = reads.name.replaceFirst(/^[^.]*/, '')
    """
    seqkit sana \\
        ${args} \\
        ${reads} \\
        -o ${prefix}${extension} > ${prefix}.log 2>&1
    """

    stub:
    def args = seqkit_sana_args ?: ''
    prefix = output_prefix ?: id
    extension = reads.name.replaceFirst(/^[^.]*/, '')
    def create_cmd = extension.endsWith('gz') ? "echo '' | gzip >" : "touch"
    """
    echo ${args}

    ${create_cmd} ${prefix}${extension}
    touch ${prefix}.log
    """
}

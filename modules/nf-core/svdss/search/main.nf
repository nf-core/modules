// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDSS_SEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        index: Path,
        svdss_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sfs: file("${prefix}.sfs.txt"),
    )

    script:
    def args = svdss_search_args ?: ''
    prefix = output_prefix ?: id
    def input_flag = reads.name.endsWith('.bam') ? '--bam' : '--fastx'
    """
    SVDSS search \\
        --threads ${task.cpus} \\
        --index ${index} \\
        ${input_flag} ${reads} \\
        ${args} \\
        > ${prefix}.sfs.txt
    """

    stub:
    def args = svdss_search_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.sfs.txt
    """
}

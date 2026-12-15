// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_SORT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        pairtools_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sorted: file("*.pairs.gz"),
    )

    script:
    def args = pairtools_sort_args ?: ''
    def prefix = output_prefix ?: id
    def buffer = task.memory.toGiga().intdiv(2)
    """
    pairtools \\
        sort \\
        ${args} \\
        --nproc ${task.cpus} \\
        --memory ${buffer}G \\
        -o ${prefix}.pairs.gz \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.pairs.gz
    """
}

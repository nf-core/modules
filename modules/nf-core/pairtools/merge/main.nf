// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        allpairs: List<Path>,
        pairtools_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pairs: file("*pairs.gz"),
    )

    script:
    def args = pairtools_merge_args ?: ''
    def prefix = output_prefix ?: "${id}_merged"
    """
    pairtools merge \
        ${args} \
        --nproc ${task.cpus} \
        -o ${prefix}.pairs.gz \
        ${allpairs.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: "${id}_merged"
    """
    echo "" | gzip > ${prefix}.pairs.gz
    """
}

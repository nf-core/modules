// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOSTILE_FETCH {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index_name: String,
        hostile_fetch_args: String?
    )

    output:
    record(
        id: id,
        index_name: index_name,
        reference: file('reference', type: 'dir'),
    )

    script:
    def args = hostile_fetch_args ?: ''
    """
    mkdir reference/
    export HOSTILE_CACHE_DIR=./reference

    hostile \\
        index \\
        fetch \\
        --name ${index_name} \\
        ${args}
    """

    stub:
    """
    mkdir reference/
    export HOSTILE_CACHE_DIR=./reference
    touch reference/human-t2t-hla.1.bt2
    touch reference/human-t2t-hla.2.bt2
    touch reference/human-t2t-hla.3.bt2
    touch reference/human-t2t-hla.4.bt2
    touch reference/human-t2t-hla.rev.1.bt2
    touch reference/human-t2t-hla.rev.2.bt2
    touch reference/human-t2t-hla.mmi
    """
}

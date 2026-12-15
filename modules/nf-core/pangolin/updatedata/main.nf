// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANGOLIN_UPDATEDATA {
    tag dbname
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        dbname: String,
        pangolin_updatedata_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = pangolin_updatedata_args ?: ''
    prefix = output_prefix ?: dbname
    """
    export XDG_CACHE_HOME=/tmp/.cache
    mkdir -p ${prefix}

    pangolin \\
        ${args} \\
        --update-data \\
        --threads ${task.cpus} \\
        --datadir ${prefix}
    """

    stub:
    prefix = output_prefix ?: dbname
    """
    mkdir -p ${prefix}
    """
}

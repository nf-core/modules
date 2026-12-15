// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPARG_DOWNLOADDATA {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        deeparg_downloaddata_args: String?
    )

    output:
    record(
        db: file("db", type: 'dir')
    )

    script:
    def args = deeparg_downloaddata_args ?: ''
    """
    # Theano needs a writable space and uses the home directory by default,
    # but the latter is not always writable, for instance when Singularity
    # is run in --no-home mode
    mkdir -p theano
    export THEANO_FLAGS="base_compiledir=\$PWD/theano"

    deeparg \\
        download_data \\
        ${args} \\
        -o db/
    """

    stub:
    def args = deeparg_downloaddata_args ?: ''
    """
    echo "deeparg \\
        download_data \\
        ${args} \\
        -o db/"

    mkdir db/
    """
}

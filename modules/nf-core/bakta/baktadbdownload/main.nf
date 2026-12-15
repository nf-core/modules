// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAKTA_BAKTADBDOWNLOAD {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        bakta_baktadbdownload_args: String?
    )

    output:
    record(
        db: file("db*")
    )

    script:
    def args = bakta_baktadbdownload_args ?: ''
    """
    ## Fake home due to fontconfig 'no writeable cache directory' issue
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    bakta_db \\
        download \\
        ${args}
    """

    stub:
    def args = bakta_baktadbdownload_args ?: ''
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export FONTCONFIG_PATH=\$PWD/.fontconfig
    export XDG_CACHE_HOME=\$PWD/.cache
    mkdir .fontconfig .cache

    echo "bakta_db \\
        download \\
        ${args}"

    mkdir -p db
    touch db/version.json
    touch db/bakta.db
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYDAMAGE_FILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        csv: Path,
        pydamage_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("${prefix}_pydamage_filtered_results.csv"),
    )

    script:
    def args = pydamage_filter_args ?: ''
    prefix = output_prefix ?: id
    """
    export NUMBA_CACHE_DIR=./tmp
    export MPLCONFIGDIR=./tmp

    pydamage \\
        ${args} \\
        filter \\
        ${csv}

    mv pydamage_results/pydamage_filtered_results.csv ${prefix}_pydamage_filtered_results.csv
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_pydamage_filtered_results.csv
    """
}

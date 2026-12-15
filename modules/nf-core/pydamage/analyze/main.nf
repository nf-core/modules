// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYDAMAGE_ANALYZE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        pydamage_analyze_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("${prefix}_pydamage_results.csv"),
    )

    script:
    def args = pydamage_analyze_args ?: ''
    prefix = output_prefix ?: id
    """
    export NUMBA_CACHE_DIR=./tmp
    export MPLCONFIGDIR=./tmp

    pydamage \\
        analyze \\
        ${args} \\
        -p ${task.cpus} \\
        ${bam}

    mv pydamage_results/pydamage_results.csv ${prefix}_pydamage_results.csv
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_pydamage_results.csv
    """
}

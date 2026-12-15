// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TOBIAS_SCOREBIGWIG {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signal: Path,
        regions: Path,
        tobias_scorebigwig_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        footprints: file("*_footprints.bw"),
    )

    script:
    def args = tobias_scorebigwig_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkdir -p .matplotlib
    export MPLCONFIGDIR="\${PWD}/.matplotlib"

    TOBIAS ScoreBigwig \\
        --signal ${signal} \\
        --regions ${regions} \\
        --output ${prefix}_footprints.bw \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_footprints.bw
    """
}

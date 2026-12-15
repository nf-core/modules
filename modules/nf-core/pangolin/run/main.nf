// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANGOLIN_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path?,
        pangolin_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file('*.csv'),
    )

    script:
    def args = pangolin_run_args ?: ''
    def prefix = output_prefix ?: id
    def db_command = db ? "--datadir ${db}" : ''
    """
    export XDG_CACHE_HOME=/tmp/.cache

    pangolin \\
        ${fasta}\\
        ${db_command} \\
        --outfile ${prefix}.pangolin.csv \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export XDG_CACHE_HOME=/tmp/.cache

    touch ${prefix}.pangolin.csv
    """
}

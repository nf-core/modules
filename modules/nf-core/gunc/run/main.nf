// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GUNC_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta_files: Set<Path>,
        db: Path,
        gunc_run_args: String?
    )

    stage:
    stageAs fasta_files, 'input_files/*'

    output:
    record(
        id: id,
        maxcss_level_tsv: file("*maxCSS_level.tsv"),
        all_levels_tsv: file("*all_levels.tsv", optional: true),
    )

    script:
    def args = gunc_run_args ?: ''
    """
    ls input_files/* > input_files.txt
    gunc \\
        run \\
        --input_file input_files.txt \\
        --db_file ${db} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    touch maxCSS_level.tsv all_levels.tsv
    """
}

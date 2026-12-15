// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKM2_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: List<Path>,
        db: Path,
        checkm2_predict_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, "input_bins/*"

    output:
    record(
        id: id,
        checkm2_output: file(prefix, type: 'dir'),
        checkm2_tsv: file("${prefix}_checkm2_report.tsv"),
    )

    script:
    def args = checkm2_predict_args ?: ''
    prefix = output_prefix ?: id
    """
    # Passing the database via CHECKM2DB instead of --database_path skips CheckM2's
    # hardcoded checksum check, allowing custom/reduced databases (e.g. for testing)
    export CHECKM2DB=${db}

    checkm2 \\
        predict \\
        --input ${fasta.join(' ')} \\
        --output-directory ${prefix} \\
        --threads ${task.cpus} \\
        ${args}

    cp ${prefix}/quality_report.tsv ${prefix}_checkm2_report.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    touch ${prefix}_checkm2_report.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKM_LINEAGEWF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Set<Path>,
        db: Path?,
        fasta_ext: String,
        checkm_lineagewf_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'input_bins/*'

    output:
    record(
        id: id,
        checkm_output: file(prefix, type: 'dir'),
        marker_file: file("${prefix}/lineage.ms.gz"),
        checkm_tsv: file("${prefix}.tsv"),
    )

    script:
    def args = checkm_lineagewf_args ?: ''
    def checkm_db = db ? "export CHECKM_DATA_PATH=${db}" : ""
    prefix = output_prefix ?: id
    """
    ${checkm_db}

    checkm \\
        lineage_wf \\
        -t ${task.cpus} \\
        -x ${fasta_ext} \\
        ${args} \\
        input_bins/ \\
        ${prefix}

    cp ${prefix}/quality_report.tsv ${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p checkm_dummy_db
    export CHECKM_DATA_PATH=\$PWD/checkm_dummy_db
    mkdir ${prefix}/
    echo "" | gzip > ${prefix}/lineage.ms.gz
    touch ${prefix}/quality_report.tsv ${prefix}.tsv
    """
}

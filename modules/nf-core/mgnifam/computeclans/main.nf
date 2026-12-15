// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MGNIFAM_COMPUTECLANS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        members: List<Path>,
        fasta_file: Path?,
        mgnifam_computeclans_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clans: file("${prefix}/${prefix}_clans.csv"),
        clan_edges: file("${prefix}/${prefix}_clan_edges.csv"),
        log: file("${prefix}/${prefix}_clans.log"),
        summary: file("${prefix}/${prefix}_clans_summary.json"),
    )

    script:
    def args = mgnifam_computeclans_args ?: ''
    prefix = output_prefix ?: id
    def fasta = fasta_file ? "--fasta_file \"${fasta_file}\"" : ''
    """
    mgnifam compute_clans \\
        --members ${members.join(' ')} \\
        --output_dir "${prefix}" \\
        --cpus ${task.cpus} \\
        --chunk_id "${prefix}" \\
        --tmp_dir . \\
        ${fasta} \\
        ${args}
    """

    stub:
    def args = mgnifam_computeclans_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}
    touch ${prefix}/${prefix}_clans.csv
    touch ${prefix}/${prefix}_clan_edges.csv
    touch ${prefix}/${prefix}_clans.log
    touch ${prefix}/${prefix}_clans_summary.json
    """
}

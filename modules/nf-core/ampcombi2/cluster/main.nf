// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPCOMBI2_CLUSTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        summary_file: Path,
        ampcombi2_cluster_args: String?
    )

    output:
    record(
        id: id,
        cluster_tsv: file("Ampcombi_summary_cluster.tsv"),
        rep_cluster_tsv: file("Ampcombi_summary_cluster_representative_seq.tsv"),
        log: file("Ampcombi_cluster.log", optional: true),
    )

    script:
    def args = ampcombi2_cluster_args ?: ''
    """
    ampcombi cluster \\
        --ampcombi_summary ${summary_file} \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    """
    touch Ampcombi_summary_cluster.tsv
    touch Ampcombi_summary_cluster_representative_seq.tsv
    touch Ampcombi_cluster.log
    """
}

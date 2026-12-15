// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ODGI_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        graph: Path,
        odgi_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.og.stats.tsv", optional: true),
        yaml: file("*.og.stats.yaml", optional: true),
    )

    script:
    def args = odgi_stats_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = "og.stats.tsv"
    if (args.contains("--yaml") || args.contains("--multiqc")) {
        suffix = "og.stats.yaml"
    }
    """
    odgi \\
        stats \\
        --threads ${task.cpus} \\
        --idx ${graph} \\
        ${args} > ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.og.stats.tsv
    """
}

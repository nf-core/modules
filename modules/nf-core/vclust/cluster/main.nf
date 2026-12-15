// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCLUST_CLUSTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: Path,
        ids: Path,
        metric: String?,
        tani: Float?,
        gani: Float?,
        ani: Float?,
        vclust_cluster_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clusters: file("*.tsv"),
        log: file("*.log"),
    )

    script:
    def args = vclust_cluster_args ?: ''
    def prefix = output_prefix ?: id

    def tani_command = tani ? "--tani ${tani} " : ''
    def gani_command = gani ? "--gani ${gani} " : ''
    def ani_command = ani ? "--ani ${ani} " : ''
    def metric_command = metric ? "--metric ${metric} " : ''
    def tgani_command = tani_command + gani_command + ani_command ?: ''

    if (!metric_command) {

        error("ERROR: The metric must be specified.")
    }
    if (!tgani_command) {
        error("ERROR: At least one of the ani thresholds must be specified: --tani, --gani, --ani.")
    }
    if (!tgani_command.contains("--${metric}")) {
        error("ERROR: The metric '${metric}' must have an associated threshold.")
    }

    """
    vclust \\
        cluster \\
        ${args} \\
        ${metric_command} \\
        ${tgani_command} \\
        -i ${tsv} \\
        --ids ${ids} \\
        -o ${prefix}.cluster.tsv 2>&1 | tee ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    def tani_command = tani ? "--tani ${tani}" : ''
    def gani_command = gani ? "--gani ${gani}" : ''
    def ani_command = ani ? "--ani ${ani}" : ''
    def metric_command = metric ? "--metric ${metric}" : ''
    def tgani_command = tani_command + gani_command + ani_command ?: ''

    if (!metric_command) {

        error("ERROR: The metric must be specified.")
    }
    if (!tgani_command) {
        error("ERROR: At least one of the ani thresholds must be specified: --tani, --gani, --ani.")
    }
    if (!tgani_command.contains("${metric}")) {
        error("ERROR: The metric '${metric}' must have an associated threshold.")
    }

    """
    touch ${prefix}.clusters.tsv
    echo "${metric_command} ${tgani_command}" > ${prefix}.log
    """
}

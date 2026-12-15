// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_WGSMETRICS {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        fasta: Path,
        fai: Path,
        intervals_list: Path?,
        sentieon_wgsmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wgs_metrics: file('*.txt'),
    )

    script:
    def args = sentieon_wgsmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def interval = intervals_list ? "--interval ${intervals_list}" : ""
    def input = bam.toSorted().collect { in -> "-i ${in}" }.join(' ')
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon \\
        driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${input} \\
        ${interval} \\
        ${args} \\
        --algo WgsMetricsAlgo \\
        ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}

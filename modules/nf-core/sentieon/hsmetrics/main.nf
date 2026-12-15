// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_HSMETRICS {
    tag id
    label 'process_low'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        bait_intervals: Path,
        target_intervals: Path,
        fasta: Path,
        fai: Path,
        sentieon_hsmetrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file('*.txt'),
    )

    script:
    def args = sentieon_hsmetrics_args ?: ''
    def prefix = output_prefix ?: id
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
        ${args} \\
        --algo HsMetricAlgo \\
        --targets_list ${target_intervals} \\
        --baits_list ${bait_intervals} \\
        ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}

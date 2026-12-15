// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_DATAMETRICS {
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
        plot_results: Boolean,
        sentieon_datametrics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mq_metrics: file('*mq_metrics.txt'),
        qd_metrics: file('*qd_metrics.txt'),
        gc_summary: file('*gc_summary.txt'),
        gc_metrics: file('*gc_metrics.txt'),
        aln_metrics: file('*aln_metrics.txt'),
        is_metrics: file('*is_metrics.txt'),
        mq_plot: file('*mq_metrics.pdf', optional: true),
        qd_plot: file('*qd_metrics.pdf', optional: true),
        is_plot: file('*is_metrics.pdf', optional: true),
        gc_plot: file('*gc_metrics.pdf', optional: true),
    )

    script:
    def args = sentieon_datametrics_args ?: ''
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
        --algo GCBias --summary ${prefix}_gc_summary.txt ${prefix}_gc_metrics.txt \\
        --algo MeanQualityByCycle ${prefix}_mq_metrics.txt \\
        --algo QualDistribution ${prefix}_qd_metrics.txt \\
        --algo InsertSizeMetricAlgo ${prefix}_is_metrics.txt  \\
        --algo AlignmentStat ${prefix}_aln_metrics.txt

    if ${plot_results}
    then
        sentieon plot GCBias -o ${prefix}_gc_metrics.pdf ${prefix}_gc_metrics.txt
        sentieon plot MeanQualityByCycle -o ${prefix}_mq_metrics.pdf ${prefix}_mq_metrics.txt
        sentieon plot QualDistribution -o ${prefix}_qd_metrics.pdf  ${prefix}_qd_metrics.txt
        sentieon plot InsertSizeMetricAlgo -o ${prefix}_is_metrics.pdf ${prefix}_is_metrics.txt
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_mq_metrics.txt
    touch ${prefix}_qd_metrics.txt
    touch ${prefix}_gc_summary.txt
    touch ${prefix}_gc_metrics.txt
    touch ${prefix}_aln_metrics.txt
    touch ${prefix}_is_metrics.txt

    if ${plot_results}
    then
        touch ${prefix}_gc_metrics.pdf
        touch ${prefix}_mq_metrics.pdf
        touch ${prefix}_qd_metrics.pdf
        touch ${prefix}_is_metrics.pdf
    fi
    """
}

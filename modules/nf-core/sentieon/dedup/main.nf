// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_DEDUP {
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
        fasta_fai: Path,
        sentieon_dedup_args: String?,
        sentieon_dedup_args2: String?,
        sentieon_dedup_args3: String?,
        sentieon_dedup_args4: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cram: file("*.cram", optional: true),
        crai: file("*.crai", optional: true),
        bam: file("*.bam", optional: true),
        bai: file("*.bai"),
        score: file("*.score"),
        metrics: file("*.metrics"),
        metrics_multiqc_tsv: file("*.metrics.multiqc.tsv"),
    )

    script:
    def args = sentieon_dedup_args ?: ''
    def args2 = sentieon_dedup_args2 ?: ''
    def args3 = sentieon_dedup_args3 ?: ''
    def args4 = sentieon_dedup_args4 ?: ''
    def prefix = output_prefix ?: "${id}.cram"
    def metrics = "${prefix}.metrics"
    def input_list = bam.collect { input -> "-i ${input}" }.join(' ')
    def prefix_basename = prefix.substring(0, prefix.lastIndexOf("."))
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver ${args} -t ${task.cpus} ${input_list} -r ${fasta} --algo LocusCollector ${args2} --fun score_info ${prefix_basename}.score
    sentieon driver ${args3} -t ${task.cpus} ${input_list} -r ${fasta} --algo Dedup ${args4} --score_info ${prefix_basename}.score --metrics ${metrics} ${prefix}

    # This following tsv-file is produced in order to get a proper tsv-file with Dedup-metrics for importing in MultiQC as "custom content".
    # It should be removed once MultiQC has a module for displaying Dedup-metrics.
    head -3 ${metrics} > ${metrics}.multiqc.tsv
    """

    stub:
    def prefix = output_prefix ?: "${id}.cram"
    def metrics = "${prefix}.metrics"
    def prefix_basename = prefix.substring(0, prefix.lastIndexOf("."))

    """
    touch "${prefix}"
    touch "${prefix}.crai"
    touch "${prefix}.bai"
    touch "${metrics}"
    touch "${metrics}.multiqc.tsv"
    touch "${prefix_basename}.score"
    """
}

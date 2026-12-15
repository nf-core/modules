// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TELOMEREHUNTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor_bam: Path,
        tumor_bai: Path,
        control_bam: Path?,
        control_bai: Path?,
        fasta: Path,
        fai: Path,
        cytoband: Path?,
        telomerehunter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file("${prefix}/${prefix}_summary.tsv"),
        tumor: file("${prefix}/tumor_TelomerCnt_${prefix}/", type: 'dir'),
        control: file("${prefix}/control_TelomerCnt_${prefix}/", type: 'dir', optional: true),
    )

    script:
    def args = telomerehunter_args ?: ''
    prefix = output_prefix ?: id
    def cytoband_arg = cytoband ? "-b ${cytoband}" : ""
    // telomerehunter doesn't support CRAM (pysam opened in BAM-only mode)
    def tumor_is_cram = tumor_bam.name.endsWith(".cram")
    def control_is_cram = control_bam ? control_bam.name.endsWith(".cram") : false
    def tumor = tumor_is_cram ? "tumor.bam" : "${tumor_bam}"
    def control = control_bam ? (control_is_cram ? "control.bam" : "${control_bam}") : ""
    def tumor_to_bam_cmd = tumor_is_cram ? "samtools view -T ${fasta} -b -o tumor.bam ${tumor_bam} && samtools index tumor.bam" : ""
    def control_to_bam_cmd = control_is_cram ? "samtools view -T ${fasta} -b -o control.bam ${control_bam} && samtools index control.bam" : ""
    """
    ${tumor_to_bam_cmd}
    ${control_to_bam_cmd}

    telomerehunter \\
        -ibt ${tumor} \\
        ${control ? "-ibc ${control}" : ""} \\
        ${cytoband_arg} \\
        -o . \\
        -p ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    def control_stub = control_bam
        ? """
    mkdir -p ${prefix}/control_TelomerCnt_${prefix}
    touch ${prefix}/control_TelomerCnt_${prefix}/${prefix}_control_summary.tsv
    """
        : ""
    """
    mkdir -p ${prefix}/tumor_TelomerCnt_${prefix}
    touch ${prefix}/${prefix}_summary.tsv
    touch ${prefix}/tumor_TelomerCnt_${prefix}/${prefix}_tumor_summary.tsv
    ${control_stub}
    """
}

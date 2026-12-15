// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIPHASE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: Set<Path>,
        snv: Path?,
        snv_index: Path?,
        sv: Path?,
        sv_index: Path?,
        fasta: Path,
        fai: Path?,
        samples: List<String>?,
        output_bam: Boolean,
        summary_file: Boolean,
        blocks_file: Boolean,
        stats_file: Boolean,
        haplotag_file: Boolean,
        file_format: String,
        hiphase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcfs: file("*_snv_phased.vcf.gz", optional: true),
        sv_vcfs: file("*_sv_phased.vcf.gz", optional: true),
        vcfs_indexes: file("*_snv_phased.vcf.gz.{tbi,csi}", optional: true),
        sv_vcfs_indexes: file("*_sv_phased.vcf.gz.{tbi,csi}", optional: true),
        summary_tsv: file("*.summary.tsv", optional: true),
        summary_csv: file("*.summary.csv", optional: true),
        blocks_tsv: file("*.blocks.tsv", optional: true),
        blocks_csv: file("*.blocks.csv", optional: true),
        stats_tsv: file("*.stats.tsv", optional: true),
        stats_csv: file("*.stats.csv", optional: true),
        haplotag_tsv: file("*.haplotag.tsv", optional: true),
        haplotag_csv: file("*.haplotag.csv", optional: true),
        bams: files("*.bam", optional: true),
        bams_indexes: files("*.bam.{bai,csi}", optional: true),
    )

    script:
    def args = hiphase_args ?: ''
    def prefix = output_prefix ?: id
    // This is set up to allow for co-phasing SNVs and SVs, each input with their own VCF and output separately.
    // The VCF files can contain multiple samples, with multiple BAM files, and the samples to be phased can be specified with the sample argument.
    def snv_args = snv ? "--vcf ${snv} --output-vcf ${prefix}_snv_phased.vcf.gz" : ''
    def sv_args = sv ? "--vcf ${sv} --output-vcf ${prefix}_sv_phased.vcf.gz" : ''
    // Cannot use prefix for bam outputs as we can have multiple output BAM files leading to name collisions.
    def bam_args = bams
        .collect { bam ->
            "--bam ${bam} ${output_bam ? '--output-bam' : ''} ${output_bam ? "${bam.baseName}_haplotagged.bam" : ''}"
        }
        .join(" ")
    def sample_args = samples ? samples.collect { sample -> "--sample-name ${sample}" }.join(" ") : ''

    def summary_file_arg = summary_file ? "--summary-file ${prefix}.summary.${file_format}" : ''
    def blocks_file_arg = blocks_file ? "--blocks-file ${prefix}.blocks.${file_format}" : ''
    def stats_file_arg = stats_file ? "--stats-file ${prefix}.stats.${file_format}" : ''
    def haplotag_file_arg = haplotag_file ? "--haplotag-file ${prefix}.haplotag.${file_format}" : ''
    """
    hiphase \
        ${args} \
        --threads ${task.cpus} \\
        --reference ${fasta} \\
        ${sample_args} \\
        ${bam_args} \\
        ${snv_args} \\
        ${sv_args} \\
        ${summary_file_arg} \\
        ${blocks_file_arg} \\
        ${stats_file_arg} \\
        ${haplotag_file_arg}
    """

    stub:
    def prefix = output_prefix ?: id
    def args = hiphase_args ?: ''

    def bam_index_format = args.contains('--csi-index') ? 'csi' : 'bai'
    def vcf_index_format = args.contains('--csi-index') ? 'csi' : 'tbi'
    def touch_bams = output_bam ? bams.collect { bam -> "touch ${bam.baseName}_haplotagged.bam" }.join("\n") : ''
    def touch_bams_indexes = output_bam ? bams.collect { bam -> "touch ${bam.baseName}_haplotagged.bam.${bam_index_format}" }.join("\n") : ''
    def touch_snv_vcf = snv ? "echo | gzip > ${prefix}_snv_phased.vcf.gz" : ''
    def touch_snv_vcf_index = snv ? "touch ${prefix}_snv_phased.vcf.gz.${vcf_index_format}" : ''
    def touch_sv_vcf = sv ? "echo | gzip > ${prefix}_sv_phased.vcf.gz" : ''
    def touch_sv_vcf_index = sv ? "touch ${prefix}_sv_phased.vcf.gz.${vcf_index_format}" : ''
    def touch_summary_file = summary_file ? "touch ${prefix}.summary.${file_format}" : ''
    def touch_blocks_file = blocks_file ? "touch ${prefix}.blocks.${file_format}" : ''
    def touch_stats_file = stats_file ? "touch ${prefix}.stats.${file_format}" : ''
    def touch_haplotag_file = haplotag_file ? "touch ${prefix}.haplotag.${file_format}" : ''
    """
    ${touch_bams}
    ${touch_bams_indexes}
    ${touch_snv_vcf}
    ${touch_snv_vcf_index}
    ${touch_sv_vcf}
    ${touch_sv_vcf_index}
    ${touch_summary_file}
    ${touch_blocks_file}
    ${touch_stats_file}
    ${touch_haplotag_file}
    """
}

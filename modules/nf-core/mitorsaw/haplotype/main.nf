// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MITORSAW_HAPLOTYPE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        include_hap_stats: Boolean,
        include_debug_output: Boolean,
        mitorsaw_haplotype_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*${prefix}.vcf.gz"),
        tbi: file("*${prefix}.vcf.gz.tbi"),
        stats: file("${prefix}.json", optional: true),
        coverage_stats: file("${prefix}_debug/coverage_stats.json", optional: true),
        sequences_chrM: file("${prefix}_debug/sequences_chrM.fa", optional: true),
        custom_alignments_bam: file("${prefix}_debug/mito_igv_custom/custom_alignments.bam", optional: true),
        custom_alignments_bai: file("${prefix}_debug/mito_igv_custom/custom_alignments.bam.bai", optional: true),
        igv_session: file("${prefix}_debug/mito_igv_custom/custom_igv_session.xml", optional: true),
        custom_ref_fa: file("${prefix}_debug/mito_igv_custom/custom_reference.fa", optional: true),
        custom_ref_fai: file("${prefix}_debug/mito_igv_custom/custom_reference.fa.fai", optional: true),
        custom_regions: file("${prefix}_debug/mito_igv_custom/custom_regions.bed", optional: true),
    )

    script:
    def args = mitorsaw_haplotype_args ?: ''
    prefix = output_prefix ?: id

    def output_hap_stats = include_hap_stats ? "--output-hap-stats ${prefix}.json" : ''
    def debug_output = include_debug_output ? "--output-debug ${prefix}_debug" : ''

    """
    mitorsaw haplotype \\
        ${args} \\
        --reference ${fasta} \\
        --bam ${bam} \\
        --output-vcf ${prefix}.vcf.gz \\
        ${output_hap_stats} \\
        ${debug_output}
    """

    stub:
    def args = mitorsaw_haplotype_args ?: ''
    prefix = output_prefix ?: id
    def touch_hap_stats = include_hap_stats ? "touch ${prefix}.json" : ''
    def debug_dir = "${prefix}_debug"
    def igv_dir = "${debug_dir}/mito_igv_custom"
    def mkdir_debug = include_debug_output ? "mkdir -p ${igv_dir}" : ''
    def debug_files = [
        "${debug_dir}/coverage_stats.json",
        "${debug_dir}/sequences_chrM.fa",
        "${igv_dir}/custom_alignments.bam",
        "${igv_dir}/custom_alignments.bam.bai",
        "${igv_dir}/custom_igv_session.xml",
        "${igv_dir}/custom_reference.fa",
        "${igv_dir}/custom_reference.fa.fai",
        "${igv_dir}/custom_regions.bed",
    ]
    def touch_debug_files = include_debug_output ? "touch ${debug_files.join(' ')}" : ''
    """
    echo ${args}

    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    ${touch_hap_stats}
    ${mkdir_debug}
    ${touch_debug_files}
    """
}

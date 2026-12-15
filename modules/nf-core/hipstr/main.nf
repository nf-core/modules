// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIPSTR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment_files: List<Path>,
        alignment_indices: Set<Path>,
        alignment_file_list: Path?,
        fasta: Path,
        fai: Path?,
        ref_regions: Path,
        ref_vcf: Path?,
        ref_vcf_tbi: Path?,
        snp_vcf: Path?,
        snp_vcf_tbi: Path?,
        stutter_in: Path?,
        fam: Path?,
        hap_chr_file: Path?,
        save_log: Boolean,
        save_viz: Boolean,
        save_stutter: Boolean,
        hipstr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        log: file("*.log.txt", optional: true),
        viz: file("*.viz.gz", optional: true),
        stutter: file("*.stutter_models.txt", optional: true),
    )

    script:
    def args = hipstr_args ?: ''
    def prefix = output_prefix ?: id

    if (alignment_file_list) {
        log.warn("alignment_file_list is less portable: paths inside it are not staged by Nextflow. Use alignment_files + alignment_indices instead.")
    }

    def log_arg = save_log ? "--log ${prefix}.log.txt" : ''
    def viz_arg = save_viz ? "--viz-out ${prefix}.viz.gz" : ''
    def stutter_out_arg = save_stutter ? "--stutter-out ${prefix}.stutter_models.txt" : ''

    def ref_vcf_arg = ref_vcf ? "--ref-vcf ${ref_vcf}" : ''
    def snp_vcf_arg = snp_vcf ? "--snp-vcf ${snp_vcf}" : ''
    def stutter_in_arg = stutter_in ? "--stutter-in ${stutter_in}" : ''
    def fam_arg = fam ? "--fam ${fam}" : ''
    def hap_chr_file_arg = hap_chr_file ? "--hap-chr-file ${hap_chr_file}" : ''

    def alignment_file_list_arg = alignment_file_list ? "--bam-files ${alignment_file_list}" : ''
    def bams_arg = alignment_files ? "--bams ${alignment_files.join(',')}" : ''

    """
    HipSTR \\
        ${bams_arg} \\
        ${alignment_file_list_arg} \\
        --fasta ${fasta} \\
        --regions ${ref_regions} \\
        --str-vcf ${prefix}.vcf.gz \\
        ${ref_vcf_arg} \\
        ${snp_vcf_arg} \\
        ${stutter_in_arg} \\
        ${fam_arg} \\
        ${hap_chr_file_arg} \\
        ${log_arg} \\
        ${viz_arg} \\
        ${stutter_out_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.log.txt
    echo "" | gzip >  ${prefix}.viz.gz
    touch ${prefix}.stutter_models.txt
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_HAPLOTYPER {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        intervals: Path?,
        recal_table: Path?,
        fasta: Path,
        fai: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        emit_vcf: String?,
        emit_gvcf: Boolean,
        sentieon_haplotyper_args: String?,
        sentieon_haplotyper_args2: String?,
        sentieon_haplotyper_args3: String?,
        output_prefix: String?
    )

    output:
    // added the substring ".unfiltered" in the filename of the vcf-files since without that the g.vcf.gz-files were ending up in the vcf-channel
    record(
        id: id,
        vcf: file("*.unfiltered.vcf.gz", optional: true),
        vcf_tbi: file("*.unfiltered.vcf.gz.tbi", optional: true),
        // these output-files have to have the extension ".vcf.gz", otherwise the subsequent GATK-MergeVCFs will fail.
        gvcf: file("*.g.vcf.gz", optional: true),
        gvcf_tbi: file("*.g.vcf.gz.tbi", optional: true),
    )

    script:
    def args = sentieon_haplotyper_args ?: '' // options for the driver
    def args2 = sentieon_haplotyper_args2 ?: '' // options for the vcf generation
    def args3 = sentieon_haplotyper_args3 ?: '' // options for the gvcf generation
    def prefix = output_prefix ?: id
    def input_list = input.collect { in -> "-i ${in}" }.join(' ')
    def dbsnp_command = dbsnp ? "-d ${dbsnp} " : ""
    def interval_command = intervals ? "--interval ${intervals}" : ""
    def recal_table_command = recal_table ? "-q ${recal_table}" : ""
    def base_cmd = '--algo Haplotyper ' + dbsnp_command

    // The Sentieon --algo Haplotyper can create a VCF or gVCF but not both
    // Luckily, we can run it twice while reading the BAM once, therefore we construct the two separate commands
    // and run them twice while using the sentieon driver once. This allows us to create both types of VCF indels
    // one process

    // Create VCF command to export a VCF
    def vcf_cmd = emit_vcf
        ? base_cmd + args2 + ' --emit_mode ' + emit_vcf + ' ' + prefix + '.unfiltered.vcf.gz'
        : ""

    // Create a gVCF command to export a gVCF
    def gvcf_cmd = emit_gvcf
        ? base_cmd + args3 + ' --emit_mode gvcf ' + prefix + '.g.vcf.gz'
        : ""

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        ${args} \\
        -r ${fasta} \\
        -t ${task.cpus} \\
        ${interval_command} \\
        ${input_list} \\
        ${recal_table_command} \\
        ${vcf_cmd} \\
        ${gvcf_cmd}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.unfiltered.vcf.gz
    touch ${prefix}.unfiltered.vcf.gz.tbi
    echo "" | gzip > ${prefix}.g.vcf.gz
    touch ${prefix}.g.vcf.gz.tbi
    """
}

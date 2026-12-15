// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_DNASCOPE {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        ml_model: Path?,
        pcr_indel_model: String?,
        emit_vcf: String?,
        emit_gvcf: Boolean,
        sentieon_dnascope_args: String?,
        sentieon_dnascope_args2: String?,
        sentieon_dnascope_args3: String?,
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
    def args = sentieon_dnascope_args ?: ''
    // options for the driver
    def args2 = sentieon_dnascope_args2 ?: ''
    // options for the vcf generation
    def args3 = sentieon_dnascope_args3 ?: ''
    // options for the gvcf generation
    def interval = intervals ? "--interval ${intervals}" : ''
    def dbsnp_cmd = dbsnp ? "-d ${dbsnp}" : ''
    def model_cmd = ml_model ? " --model ${ml_model}" : ''
    def pcr_indel_model_cmd = pcr_indel_model ? " --pcr_indel_model ${pcr_indel_model}" : ''
    def prefix = output_prefix ?: id
    def vcf_cmd = ""
    def gvcf_cmd = ""
    def base_cmd = '--algo DNAscope ' + dbsnp_cmd + ' '

    if (emit_vcf) {
        // emit_vcf can be the empty string, 'variant', 'confident' or 'all' but NOT 'gvcf'
        vcf_cmd = base_cmd + args2 + ' ' + model_cmd + pcr_indel_model_cmd + ' --emit_mode ' + emit_vcf + ' ' + prefix + '.unfiltered.vcf.gz'
    }

    if (emit_gvcf) {
        // emit_gvcf can be either true or false
        gvcf_cmd = base_cmd + args3 + ' ' + model_cmd + pcr_indel_model_cmd + ' --emit_mode gvcf ' + prefix + '.g.vcf.gz'
    }

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        ${args} \\
        -r ${fasta} \\
        -t ${task.cpus} \\
        -i ${bam} \\
        ${interval} \\
        ${vcf_cmd} \\
        ${gvcf_cmd}
    """

    stub:
    def prefix = output_prefix ?: id
    def gvcf_cmd = emit_gvcf ? "echo \"\" | gzip > ${prefix}.g.vcf.gz; touch ${prefix}.g.vcf.gz.tbi" : ""

    """
    echo "" | gzip > ${prefix}.unfiltered.vcf.gz
    touch ${prefix}.unfiltered.vcf.gz.tbi
    ${gvcf_cmd}
    """
}

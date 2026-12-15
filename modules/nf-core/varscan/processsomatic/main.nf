// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARSCAN_PROCESSSOMATIC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        varscan_processsomatic_args: String?
    )

    output:
    record(
        id: id,
        germline_vcf: file("*.Germline.vcf.gz"),
        germline_hc_vcf: file("*.Germline.hc.vcf.gz"),
        somatic_vcf: file("*.Somatic.vcf.gz"),
        somatic_hc_vcf: file("*.Somatic.hc.vcf.gz"),
        loh_vcf: file("*.LOH.vcf.gz"),
        loh_hc_vcf: file("*.LOH.hc.vcf.gz"),
    )

    script:
    def args = varscan_processsomatic_args ?: ''
    """
    bgzip -d ${vcf}

    varscan processSomatic \\
        ${args} \\
        ${vcf.baseName}

    bgzip *.vcf
    """

    stub:
    def output_name = vcf.baseName.replace(".vcf", "")
    """
    echo "" | gzip > ${output_name}.Germline.vcf.gz
    echo "" | gzip > ${output_name}.Germline.hc.vcf.gz
    echo "" | gzip > ${output_name}.Somatic.vcf.gz
    echo "" | gzip > ${output_name}.Somatic.hc.vcf.gz
    echo "" | gzip > ${output_name}.LOH.vcf.gz
    echo "" | gzip > ${output_name}.LOH.hc.vcf.gz
    """
}

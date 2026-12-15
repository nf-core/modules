// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARSCAN_SOMATIC {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        normal_mpileup: Path,
        tumour_mpileup: Path,
        varscan_somatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf_snvs: file("*.snvs.vcf.gz"),
        vcf_indels: file("*.indels.vcf.gz"),
    )

    script:
    def args = varscan_somatic_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkfifo normal_in tumour_in
    gzip -cdf ${normal_mpileup} > normal_in &
    gzip -cdf ${tumour_mpileup} > tumour_in &

    varscan somatic \\
        normal_in \\
        tumour_in \\
        --output-snp ${prefix}.snvs.vcf \\
        --output-indel ${prefix}.indels.vcf \\
        ${args}

    rm normal_in tumour_in

    bgzip ${prefix}.snvs.vcf
    bgzip ${prefix}.indels.vcf
    """

    stub:
    def args = varscan_somatic_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.snvs.vcf.gz
    echo "" | gzip > ${prefix}.indels.vcf.gz
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUSE_SUMP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        muse_call_txt: Path,
        ref_vcf: Path,
        ref_vcf_tbi: Path,
        muse_sump_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    // -G for WGS data and -E for WES data
    def args = muse_sump_args ?: ''
    // args for bgzip
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    // MuSE complains if the timestamp of the dbsnp VCF index is older than the timestamp of the VCF itself
    // we check whether that is the case and if its not then we run touch
    """
    [ "${ref_vcf_tbi}" -ot "${ref_vcf}" ] && touch "${ref_vcf_tbi}"

    MuSE \\
        sump \\
        ${args} \\
        -I ${muse_call_txt} \\
        -n ${task.cpus} \\
        -D ${ref_vcf} \\
        -O ${prefix}.vcf

    bgzip ${args2} --threads ${task.cpus} ${prefix}.vcf
    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def args = muse_sump_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    echo ${args2}
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

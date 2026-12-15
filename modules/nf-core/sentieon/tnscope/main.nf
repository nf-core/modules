// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_TNSCOPE {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        pon: Path?,
        pon_tbi: Path?,
        cosmic: Path?,
        cosmic_tbi: Path?,
        sentieon_tnscope_args: String?,
        sentieon_tnscope_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        index: file("*.vcf.gz.tbi"),
    )

    script:
    def args = sentieon_tnscope_args ?: ''
    def args2 = sentieon_tnscope_args2 ?: ''
    def interval_str = intervals ? "--interval ${intervals}" : ''
    def cosmic_str = cosmic ? "--cosmic ${cosmic}" : ''
    def dbsnp_str = dbsnp ? "--dbsnp ${dbsnp}" : ''
    def pon_str = pon ? "--pon ${pon}" : ''
    def prefix = output_prefix ?: id
    def inputs = input.collect { in -> "-i ${in}" }.join(" ")
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${inputs} \\
        ${interval_str} \\
        ${args} \\
        --algo TNscope \\
        ${args2} \\
        ${cosmic_str} \\
        ${dbsnp_str} \\
        ${pon_str} \\
        ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

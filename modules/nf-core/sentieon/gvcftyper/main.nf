// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_GVCFTYPER {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gvcfs: List<Path>,
        tbis: List<Path>,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        sentieon_gvcftyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf_gz: file("*.vcf.gz"),
        vcf_gz_tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = sentieon_gvcftyper_args ?: ''
    def prefix = output_prefix ?: "${id}_genotyped"
    def gvcfs_input = '-v ' + gvcfs.join(' -v ')
    def dbsnp_cmd = dbsnp ? "--dbsnp ${dbsnp}" : ""
    def interval_command = intervals ? "--interval ${intervals}" : ""
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -r ${fasta} \\
        ${interval_command} \\
        --algo GVCFtyper \\
        ${args} \\
        ${gvcfs_input} \\
        ${dbsnp_cmd} \\
        ${prefix}.vcf.gz

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip >${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_DNAMODELAPPLY {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        idx: Path,
        fasta: Path,
        fai: Path,
        ml_model: Path,
        sentieon_dnamodelapply_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = sentieon_dnamodelapply_args ?: ''
    def prefix = output_prefix ?: "${id}_applied"
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${args} \\
        --algo DNAModelApply \\
        --model ${ml_model} \\
        -v ${vcf} \\
        ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}_applied"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

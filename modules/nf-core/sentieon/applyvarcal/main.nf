// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_APPLYVARCAL {
    tag id
    label 'process_low'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path,
        recal: Path,
        recal_index: Path,
        tranches: Path,
        fasta: Path,
        fai: Path,
        sentieon_applyvarcal_args: String?,
        sentieon_applyvarcal_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.tbi"),
    )

    script:
    def args = sentieon_applyvarcal_args ?: ''
    def args2 = sentieon_applyvarcal_args2 ?: ''
    def prefix = output_prefix ?: "${id}_applyvarcal"
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -r ${fasta}  \\
        -t ${task.cpus} \\
        ${args} \\
        --algo ApplyVarCal \\
        -v ${vcf} \\
        --recal ${recal} \\
        --tranches_file ${tranches} \\
        ${args2} \\
        ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}_applyvarcal"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

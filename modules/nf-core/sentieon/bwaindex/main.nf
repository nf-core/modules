// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_BWAINDEX {
    tag "${fasta}"
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        sentieon_bwaindex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("bwa", type: 'dir'),
    )

    script:
    def args = sentieon_bwaindex_args ?: ''
    def prefix = output_prefix ? "bwa/${output_prefix}" : "bwa/${fasta.baseName}"
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}
    mkdir bwa

    sentieon \\
        bwa index \\
        ${args} \\
        -p ${prefix} \\
        ${fasta}
    """

    stub:
    """
    mkdir bwa

    touch bwa/genome.amb
    touch bwa/genome.ann
    touch bwa/genome.bwt
    touch bwa/genome.pac
    touch bwa/genome.sa
    """
}

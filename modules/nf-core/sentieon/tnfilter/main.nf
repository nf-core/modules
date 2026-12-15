// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_TNFILTER {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path,
        stats: Path,
        contamination: Path?,
        segments: List<Path>?,
        orientation_priors: List<Path>?,
        fasta: Path,
        fai: Path,
        sentieon_tnfilter_args: String?,
        sentieon_tnfilter_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
        stats: file("*.vcf.gz.stats"),
    )

    script:
    def args = sentieon_tnfilter_args ?: '' // options for the driver
    def args2 = sentieon_tnfilter_args2 ?: '' // options for --algo TNfilter
    def prefix = output_prefix ?: "${id}_filtered"
    def contamination_command = contamination ? " --contamination ${contamination} " : ''
    def segments_command = segments ? segments.collect { in -> "--tumor_segments ${in}" }.join(' ') : ''
    def orientation_priors_command = orientation_priors ? orientation_priors.collect { in -> "--orientation_priors ${in}" }.join(' ') : ''
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver -r ${fasta} \\
    ${args} \\
    --algo TNfilter \\
    ${args2} \\
    -v ${vcf} \\
    ${contamination_command} \\
    ${segments_command} \\
    ${orientation_priors_command} \\
    ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: "${id}_filtered"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.vcf.gz.stats
    """
}

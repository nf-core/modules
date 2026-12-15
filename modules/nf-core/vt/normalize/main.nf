// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VT_NORMALIZE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path?,
        vt_normalize_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        fai: file("${fasta.name}.fai", optional: true),
    )

    script:
    def args = vt_normalize_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: "${id}_normalize"
    def regions = intervals ? "-i ${intervals}" : ""

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    vt normalize \\
        -o ${prefix}.vcf \\
        -r ${fasta} \\
        ${regions} \\
        ${args} \\
        ${vcf}

    bgzip ${args2} --threads ${task.cpus} ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: "${id}_normalize"

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}

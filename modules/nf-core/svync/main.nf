// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVYNC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        config: Path,
        svync_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.tbi"),
    )

    script:
    def args = svync_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    def prefix = output_prefix ?: id

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    svync \\
        ${args} \\
        --config ${config} \\
        --input ${vcf} \\
        | bgzip --threads ${task.cpus} ${args2} > ${prefix}.vcf.gz \\
        && tabix ${args3} ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

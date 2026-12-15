// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDGOVCF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        config: Path,
        fai: Path,
        bedgovcf_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = bedgovcf_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    bedgovcf \\
        ${args} \\
        --bed ${bed} \\
        --fai ${fai} \\
        --config ${config} \\
        | bgzip --stdout --threads ${task.cpus} ${args2} > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}

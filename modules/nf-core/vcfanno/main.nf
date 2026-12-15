// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCFANNO {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        specific_resources: List<Path>,
        toml: Path,
        lua: Path?,
        resources: List<Path>,
        vcfanno_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = vcfanno_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    def prefix = output_prefix ?: id
    def lua_cmd = lua ? "--lua ${lua}" : ""
    """
    vcfanno \\
        -p ${task.cpus} \\
        ${args} \\
        ${lua_cmd} \\
        ${toml} \\
        ${vcf} \\
        | bgzip ${args2} --threads ${task.cpus} \\
        > ${prefix}.vcf.gz

    tabix ${args3} ${prefix}.vcf.gz

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    """
}

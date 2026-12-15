// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DYSGU_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        fasta: Path,
        fai: Path,
        sites: Path?,
        bed: Path?,
        search_bed: Path?,
        exclude_bed: Path?,
        dysgu_run_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file('*.vcf.gz'),
        tbi: file('*.vcf.gz.tbi')
    )

    script:
    def args = dysgu_run_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    def prefix = output_prefix ?: id

    def sites_vcf = sites ? "--sites ${sites}" : ''
    def regions = bed ? "--regions ${bed}" : ''
    def search = search_bed ? "--search ${search_bed}" : ''
    def exclude = exclude_bed ? "--exclude ${exclude_bed}" : ''

    """
    dysgu run \\
        ${args} \\
        ${sites_vcf} \\
        ${regions} \\
        ${search} \\
        ${exclude} \\
        --procs ${task.cpus} \\
        --overwrite \\
        ${fasta} \\
        . \\
        ${input} \\
        | bgzip ${args2} --threads ${task.cpus} --stdout > ${prefix}.vcf.gz && tabix ${args3} ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

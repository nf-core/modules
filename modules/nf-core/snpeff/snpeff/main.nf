// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPEFF_SNPEFF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        db: String,
        cache: Path?,
        snpeff_snpeff_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.ann.vcf"),
        report: file("*.csv"),
        summary_html: file("*.html"),
        genes_txt: file("*.genes.txt"),
    )

    script:
    def args = snpeff_snpeff_args ?: ''
    def avail_mem = 6144
    if (!task.memory) {
        log.info('[snpEff] Available memory not known - defaulting to 6GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    def prefix = output_prefix ?: id
    def cache_command = cache ? "-dataDir \${PWD}/${cache}" : ""
    """
    snpEff \\
        -Xmx${avail_mem}M \\
        -XX:-UsePerfData \\
        ${db} \\
        ${args} \\
        -csvStats ${prefix}.csv \\
        ${cache_command} \\
        ${vcf} \\
        > ${prefix}.ann.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.ann.vcf
    touch ${prefix}.csv
    touch ${prefix}.html
    touch ${prefix}.genes.txt
    """
}

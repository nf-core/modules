// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRDUST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        bed: Path?,
        strdust_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.tbi", optional: true),
    )

    script:
    def args = strdust_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''

    def prefix = output_prefix ?: id
    // If region defined in args, use that, otherwise use bed if available.
    // If that isn't there, either, use --pathogenic
    def regions = args.contains("-r ") || args.contains("--region ") || args.contains("-R ") || args.contains("--region-file ") || args.contains("--pathogenic")
        ? ""
        : bed ? "--region-file ${bed}" : "--pathogenic"

    // If sorted output requested, index output
    def tabix_cmd = args.contains("--sorted") ? "tabix ${args3} ${prefix}.vcf.gz" : ''

    """
    STRdust \\
        ${args} \\
        ${regions} \\
        --threads ${task.cpus} \\
        ${fasta} \\
        ${bam} \\
        | bgzip ${args2} --threads ${task.cpus} \\
        > ${prefix}.vcf.gz
    ${tabix_cmd}
    """

    stub:
    def args = strdust_args ?: ''
    def prefix = output_prefix ?: id
    def tabix_cmd = args.contains("--sorted") ? "touch ${prefix}.vcf.gz.tbi" : ''
    """
    echo "" | bgzip > ${prefix}.vcf.gz
    ${tabix_cmd}
    """
}

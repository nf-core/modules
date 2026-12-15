// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MINIMAC4_IMPUTE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        target_vcf: Path,
        target_index: Path,
        ref_msav: Path?,
        map: Path?,
        region: String?,
        write_sites: Boolean,
        minimac4_impute_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.${extension}"),
        sites: file("${prefix}.sites.vcf.gz", optional: true),
    )

    script:
    def args = minimac4_impute_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-format bcf") || args.contains("-O bcf")
        ? "bcf"
        : args.contains("--output-format sav") || args.contains("-O sav")
            ? "sav"
            : args.contains("--output-format vcf.gz") || args.contains("-O vcf.gz")
                ? "vcf.gz"
                : args.contains("--output-format vcf") || args.contains("-O vcf")
                    ? "vcf"
                    : args.contains("--output-format ubcf") || args.contains("-O ubcf")
                        ? "ubcf"
                        : args.contains("--output-format usav") || args.contains("-O usav")
                            ? "usav"
                            : "vcf.gz"
    def map_cmd = map ? "--map ${map}" : ""
    def region_cmd = region ? "--region ${region}" : ""
    def sites_output = write_sites ? "--sites ${prefix}.sites.vcf.gz" : ""
    """
    minimac4 \\
        ${ref_msav?.name ?: ''} \\
        ${target_vcf} \\
        ${args} \\
        ${map_cmd} \\
        ${region_cmd} \\
        ${sites_output} \\
        --threads ${task.cpus} \\
        -o ${prefix}.${extension}
    """

    stub:
    def args = minimac4_impute_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-format bcf") || args.contains("-O bcf")
        ? "bcf"
        : args.contains("--output-format sav") || args.contains("-O sav")
            ? "sav"
            : args.contains("--output-format vcf.gz") || args.contains("-O vcf.gz")
                ? "vcf.gz"
                : args.contains("--output-format vcf") || args.contains("-O vcf")
                    ? "vcf"
                    : args.contains("--output-format ubcf") || args.contains("-O ubcf")
                        ? "ubcf"
                        : args.contains("--output-format usav") || args.contains("-O usav")
                            ? "usav"
                            : "vcf.gz"
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def sites_output = write_sites ? "echo '' | gzip > ${prefix}.sites.vcf.gz" : ""

    """
    ${create_cmd} ${prefix}.${extension}
    ${sites_output}
    """
}

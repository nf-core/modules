// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_REHEADER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        header: Path?,
        samples: Path?,
        fai: Path?,
        bcftools_reheader_args: String?,
        bcftools_view_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        index: file("*.{csi,tbi}", optional: true),
    )

    script:
    def args = bcftools_reheader_args ?: ''
    def prefix = output_prefix ?: id
    def fai_argument = fai ? "--fai ${fai}" : ""
    def header_argument = header ? "--header ${header}" : ""
    def samples_argument = samples ? "--samples ${samples}" : ""

    def args2 = bcftools_view_args2 ?: '--output-type z'
    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    """
    bcftools \\
        reheader \\
        ${fai_argument} \\
        ${header_argument} \\
        ${samples_argument} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${vcf} \\
        | bcftools view \\
        ${args2} \\
        --output ${prefix}.${extension}
    """

    stub:
    def args2 = bcftools_view_args2 ?: '--output-type z'
    def prefix = output_prefix ?: id

    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def index_ext = args2.contains("--write-index=tbi") || args2.contains("-W=tbi")
        ? "tbi"
        : args2.contains("--write-index=csi") || args2.contains("-W=csi")
            ? "csi"
            : args2.contains("--write-index") || args2.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index_ext ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index_ext}" : ""

    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}

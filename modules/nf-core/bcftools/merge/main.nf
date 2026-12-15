// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        tbis: List<Path>,
        bed: Path?,
        fasta: Path?,
        fai: Path?,
        bcftools_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{bcf,vcf}{,.gz}"),
        index: file("*.{csi,tbi}", optional: true),
    )

    script:
    def args = bcftools_merge_args ?: ''
    def prefix = output_prefix ?: id

    def input = (vcfs.size() > 1 ? vcfs.toSorted { vcf -> vcf.name } : vcfs).join(' ')
    def regions = bed ? "--regions-file ${bed}" : ""
    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"

    """
    bcftools merge \\
        ${args} \\
        ${regions} \\
        --threads ${task.cpus} \\
        --output ${prefix}.${extension} \\
        ${input}
    """

    stub:
    def args = bcftools_merge_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def index = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index}" : ""

    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}

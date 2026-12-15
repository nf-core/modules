// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_CSQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        fasta: Path,
        fai: Path?,
        gff3: Path,
        bcftools_csq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.${extension}"),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_csq_args ?: ''
    def prefix = output_prefix ?: id
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov") ? "vcf" : "vcf"

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    bcftools csq \\
        --output ${prefix}.${extension} \\
        --threads ${task.cpus} \\
        --fasta-ref ${fasta} \\
        --gff-annot ${gff3} \\
        ${args} \\
        ${vcf}
    """

    stub:
    def args = bcftools_csq_args ?: ''
    def prefix = output_prefix ?: id
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov") ? "vcf" : "vcf"

    def index_ext = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index_ext ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index_ext}" : ""

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}

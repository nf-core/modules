// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_ANNOTATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path?,
        annotations: Path?,
        annotations_index: Path?,
        columns: Path?,
        header_lines: Path?,
        rename_chrs: Path?,
        bcftools_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.${extension}"),
        index: file("${prefix}.${extension}.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_annotate_args ?: ''
    prefix = output_prefix ?: id
    def annotations_file = annotations ? "--annotations ${annotations}" : ''
    def columns_file = columns ? "--columns-file ${columns}" : ''
    def header_file = header_lines ? "--header-lines ${header_lines}" : ''
    def rename_chrs_file = rename_chrs ? "--rename-chrs ${rename_chrs}" : ''
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov") ? "vcf" : "vcf"
    def index_command = !index ? "bcftools index ${input}" : ''

    if (input.name == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ${index_command}

    bcftools \\
        annotate \\
        ${args} \\
        ${annotations_file} \\
        ${columns_file} \\
        ${header_file} \\
        ${rename_chrs_file} \\
        --output ${prefix}.${extension} \\
        --threads ${task.cpus} \\
        ${input}
    """

    stub:
    def args = bcftools_annotate_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov") ? "vcf" : "vcf"
    def index_extension = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W") ? "csi" : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index_extension ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index_extension}" : ""

    if (input.name == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}

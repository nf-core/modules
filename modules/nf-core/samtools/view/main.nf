// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_VIEW {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path?,
        fasta: Path?,
        fai: Path?,
        qname: Path?,
        bed: Path?,
        index_format: String?,
        samtools_view_args: String?,
        samtools_view_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        sam: file("${prefix}.sam", optional: true),
        bai: file("${prefix}.${file_type}.bai", optional: true),
        csi: file("${prefix}.${file_type}.csi", optional: true),
        crai: file("${prefix}.${file_type}.crai", optional: true),
        unselected: file("${prefix}.unselected.${file_type}", optional: true),
        unselected_index: file("${prefix}.unselected.${file_type}.{csi,crai}", optional: true),
    )

    script:
    def args = samtools_view_args ?: ''
    def args2 = samtools_view_args2 ?: ''
    prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""
    file_type = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt bam")
            ? "bam"
            : args.contains("--output-fmt cram")
                ? "cram"
                : input.extension

    def output_file = index_format ? "${prefix}.${file_type}##idx##${prefix}.${file_type}.${index_format} --write-index" : "${prefix}.${file_type}"
    // Can't choose index type of unselected file
    def readnames = qname ? "--qname-file ${qname} --output-unselected ${prefix}.unselected.${file_type}" : ""
    def bedfile = bed ? "-L ${bed}" : ""

    if ("${input}" == "${prefix}.${file_type}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (index_format) {
        if (!(index_format ==~ /bai|csi|crai/)) {
            error("Index format not one of bai, csi, crai.")
        }
        else if (file_type == "sam") {
            error("Indexing not compatible with SAM output")
        }
    }
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        view \\
        --threads ${task.cpus - 1} \\
        ${reference} \\
        ${readnames} \\
        ${bedfile} \\
        ${args} \\
        -o ${output_file} \\
        ${input} \\
        ${args2}
    """

    stub:
    def args = samtools_view_args ?: ''
    prefix = output_prefix ?: id
    file_type = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt bam")
            ? "bam"
            : args.contains("--output-fmt cram")
                ? "cram"
                : input.extension
    def default_index_format = file_type == "bam"
        ? "csi"
        : file_type == "cram" ? "crai" : ""
    def index_cmd = index_format ? "touch ${prefix}.${file_type}.${index_format}" : args.contains("--write-index") ? "touch ${prefix}.${file_type}.${default_index_format}" : ""
    def unselected = qname ? "touch ${prefix}.unselected.${file_type}" : ""
    // Can't choose index type of unselected file
    def unselected_index = qname && (args.contains("--write-index") || index_format) ? "touch ${prefix}.unselected.${file_type}.${default_index_format}" : ""

    if ("${input}" == "${prefix}.${file_type}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (index_format) {
        if (!(index_format ==~ /bai|csi|crai/)) {
            error("Index format not one of bai, csi, crai.")
        }
        else if (file_type == "sam") {
            error("Indexing not compatible with SAM output.")
        }
    }
    """
    touch ${prefix}.${file_type}
    ${index_cmd}
    ${unselected}
    ${unselected_index}
    """
}

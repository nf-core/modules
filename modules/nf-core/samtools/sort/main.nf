// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_SORT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        fasta: Path?,
        fai: Path?,
        index_format: String?,
        samtools_sort_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam, "?/*"

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        sam: file("${prefix}.sam", optional: true),
        index: file("${prefix}.${extension}.{crai,csi,bai}", optional: true),
    )

    script:
    def args = samtools_sort_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt cram")
            ? "cram"
            : "bam"
    def reference = fasta ? "--reference ${fasta}" : ""
    //setting default values
    def write_index = ""
    def output_file = "${prefix}.${extension}"

    // Update if index is requested
    if (index_format) {
        write_index = "--write-index"
        output_file = "${prefix}.${extension}##idx##${prefix}.${extension}.${index_format}"
    }
    // A List<Path> interpolates as "[a, b]" in typed processes (untyped path lists render blank-separated)
    def bam_names = bam.join(' ')
    def is_sam = bam[0].name.endsWith('.sam')
    if (index_format) {
        if (!(index_format in ['bai', 'csi', 'crai'])) {
            error("Index format not one of bai, csi, crai.")
        }
        else if (extension == "sam") {
            error("Indexing not compatible with SAM output")
        }
    }
    if (bam_names == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (bam_names == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def input_source = is_sam ? bam_names : "-"
    def pre_command = is_sam ? "" : "samtools cat ${bam_names} | "

    """
    ${pre_command}samtools sort \\
        ${args} \\
        -T ${prefix} \\
        --threads ${task.cpus} \\
        ${reference} \\
        -o ${output_file} \\
        ${write_index} \\
        ${input_source}
    """

    stub:
    def args = samtools_sort_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt cram")
            ? "cram"
            : "bam"

    if (index_format) {
        if (!(index_format in ['bai', 'csi', 'crai'])) {
            error("Index format not one of bai, csi, crai.")
        }
        else if (extension == "sam") {
            error("Indexing not compatible with SAM output")
        }
    }

    index = index_format ? "touch ${prefix}.${extension}.${index_format}" : ""

    """
    touch ${prefix}.${extension}
    ${index}
    """
}

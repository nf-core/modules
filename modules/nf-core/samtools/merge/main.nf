// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_MERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_files: List<Path>,
        index_files: List<Path>?,
        fasta: Path?,
        fai: Path?,
        gzi: Path?,
        index_format: String?,
        samtools_merge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input_files, '?/*'
    stageAs index_files, '?/*'

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        index: file("${prefix}.${file_type}.{bai,crai,csi}", optional: true),
    )

    script:
    def args = samtools_merge_args ?: ''
    prefix = output_prefix ?: id
    file_type = input_files[0].extension
    def reference = fasta ? "--reference ${fasta}" : ""
    //setting default values
    def write_index = ""
    def output_file = "${prefix}.${file_type}"

    // Update if index is requested
    if (index_format) {
        if (!(index_format ==~ /bai|csi|crai/)) {
            error("Index format not one of bai, csi, crai.")
        }
        write_index = "--write-index"
        output_file = "${prefix}.${file_type}##idx##${prefix}.${file_type}.${index_format}"
    }
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        merge \\
        --threads ${task.cpus - 1} \\
        ${write_index} \\
        ${args} \\
        ${reference} \\
        ${output_file} \\
        ${input_files.join(' ')}
    """

    stub:
    prefix = output_prefix ?: id
    file_type = input_files[0].extension

    if (index_format) {
        if (!(index_format ==~ /bai|csi|crai/)) {
            error("Index format not one of bai, csi, crai.")
        }
    }

    def index = index_format ? "touch ${prefix}.${file_type}.${index_format}" : ""

    """
    touch ${prefix}.${file_type}
    ${index}
    """
}

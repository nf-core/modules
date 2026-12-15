// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MINIMAP2_ALIGN {
    tag id
    label 'process_high'

    // Note: the versions here need to match the versions used in the mulled container below and minimap2/index
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        reference: Path?,
        bam_format: Boolean,
        bam_index_extension: String?,
        cigar_paf_format: Boolean,
        cigar_bam: Boolean,
        minimap2_align_args: String?,
        samtools_sort_args: String?,
        samtools_reset_args: String?,
        samtools_fastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        paf: file("*.paf", optional: true),
        bam: file("*.bam", optional: true),
        index: file("*.bam.${bam_index_extension}", optional: true),
    )

    script:
    def args = minimap2_align_args ?: ''
    def args2 = samtools_sort_args ?: ''
    def args3 = samtools_reset_args ?: ''
    def args4 = samtools_fastq_args ?: ''
    def prefix = output_prefix ?: id
    def bam_index = bam_index_extension ? "${prefix}.bam##idx##${prefix}.bam.${bam_index_extension} --write-index" : "${prefix}.bam"
    def bam_output = bam_format ? "-a | samtools sort -@ ${task.cpus - 1} -o ${bam_index} ${args2}" : "-o ${prefix}.paf"
    def cigar_paf = cigar_paf_format && !bam_format ? "-c" : ''
    def set_cigar_bam = cigar_bam && bam_format ? "-L" : ''
    def bam_input = reads.size() == 1 && "${reads[0].extension}" ==~ /sam|bam|cram/
    def samtools_reset_fastq = bam_input ? "samtools reset --threads ${task.cpus - 1} ${args3} ${reads.join(' ')} | samtools fastq --threads ${task.cpus - 1} ${args4} |" : ''
    def query = bam_input ? "-" : reads.join(' ')
    if (!reference && bam_input) {
        error("Error: minimap2/align BAM input mode requires reference")
    }
    def target = reference ? "${reference}" : reads.join(' ')
    """
    ${samtools_reset_fastq} \\
    minimap2 \\
        ${args} \\
        -t ${task.cpus} \\
        ${target} \\
        ${query} \\
        ${cigar_paf} \\
        ${set_cigar_bam} \\
        ${bam_output}
    """

    stub:
    def prefix = output_prefix ?: id
    def output_file = bam_format ? "${prefix}.bam" : "${prefix}.paf"
    def bam_index = bam_index_extension ? "touch ${prefix}.bam.${bam_index_extension}" : ""
    def bam_input = reads.size() == 1 && "${reads[0].extension}" ==~ /sam|bam|cram/
    if (bam_input && !reference) {
        error("Error: minimap2/align BAM input mode requires reference!")
    }
    """
    touch ${output_file}
    ${bam_index}
    """
}

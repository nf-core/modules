// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEGEMEHL_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        segemehl_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("${prefix}/${prefix}.${suffix}"),
        trans_alignments: file("${prefix}/${prefix}.trns.txt", optional: true),
        multi_bed: file("${prefix}/${prefix}.mult.bed", optional: true),
        single_bed: file("${prefix}/${prefix}.sngl.bed", optional: true),
    )

    script:
    def args = segemehl_align_args ?: ''
    prefix = output_prefix ?: id
    def reads_opt = single_end ? "-q ${reads.join(' ')}" : "-q ${reads[0]} -p ${reads[1]}"
    suffix = (args.contains("-b") || args.contains("--bamabafixoida")) ? "bam" : "sam"
    """
    mkdir -p ${prefix}

    segemehl.x \\
        -t ${task.cpus} \\
        -d ${fasta} \\
        -i ${index} \\
        ${reads_opt} \\
        ${args} \\
        -o ${prefix}/${prefix}.${suffix}
    """

    stub:
    def args = segemehl_align_args ?: ''
    prefix = output_prefix ?: id
    suffix = (args.contains("-b") || args.contains("--bamabafixoida")) ? "bam" : "sam"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.${suffix}
    """
}

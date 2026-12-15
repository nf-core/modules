// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_BAMCOVERAGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path?,
        fasta_fai: Path?,
        blacklist: Path?,
        deeptools_bamcoverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigwig: file("*.bigWig", optional: true),
        bedgraph: file("*.bedgraph", optional: true),
    )

    script:
    def args = deeptools_bamcoverage_args ?: ''
    def prefix = output_prefix ?: id
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""
    def extension = args.contains("--outFileFormat bedgraph") || args.contains("-of bedgraph") ? "bedgraph" : "bigWig"

    // cram_input is currently not working with deeptools
    // therefore it's required to convert cram to bam first
    def is_cram = input.extension == "cram" ? true : false
    def input_out = is_cram ? input.baseName + ".bam" : "${input}"
    def fai_reference = fasta_fai ? "--fai-reference ${fasta_fai}" : ""

    if (is_cram) {
        """
        samtools view -T ${fasta} ${input} ${fai_reference} -@ ${task.cpus} -o ${input_out}
        samtools index -b ${input_out} -@ ${task.cpus}

        bamCoverage \\
            --bam ${input_out} \\
            ${args} \\
            --numberOfProcessors ${task.cpus} \\
            --outFileName ${prefix}.${extension} \\
            ${blacklist_cmd}
        """
    }
    else {
        """
        bamCoverage \\
            --bam ${input_out} \\
            ${args} \\
            --numberOfProcessors ${task.cpus} \\
            --outFileName ${prefix}.${extension} \\
            ${blacklist_cmd}
        """
    }

    stub:
    def args = deeptools_bamcoverage_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--outFileFormat bedgraph") || args.contains("-of bedgraph") ? "bedgraph" : "bigWig"
    """
    touch ${prefix}.${extension}
    """
}

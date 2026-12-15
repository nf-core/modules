// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWA_MEM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        index: Path,
        fasta: Path?,
        sort_bam: Boolean,
        bwa_mem_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
        sam: file("*.sam", optional: true),
        csi: file("*.csi", optional: true),
        crai: file("*.crai", optional: true),
    )

    script:
    def args = bwa_mem_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def samtools_command = sort_bam ? 'sort' : 'view'
    def extension = args2.contains("--output-fmt sam")
        ? "sam"
        : args2.contains("--output-fmt cram")
            ? "cram"
            : sort_bam && args2.contains("-O cram")
                ? "cram"
                : !sort_bam && args2.contains("-C")
                    ? "cram"
                    : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }
    //
    // For SAM output we can skip samtools view
    //
    def pipe_command = ""
    if (extension == "sam") {
        pipe_command = "> ${prefix}.${extension}"
    }
    else {
        pipe_command = "| samtools ${samtools_command} ${args2} ${reference} --threads ${task.cpus} -o ${prefix}.${extension} -"
    }
    """
    INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

    bwa mem \\
        ${args} \\
        -t ${task.cpus} \\
        \$INDEX \\
        ${reads.join(' ')} \\
        ${pipe_command}
    """

    stub:
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args2.contains("--output-fmt sam")
        ? "sam"
        : args2.contains("--output-fmt cram")
            ? "cram"
            : sort_bam && args2.contains("-O cram")
                ? "cram"
                : !sort_bam && args2.contains("-C")
                    ? "cram"
                    : "bam"
    """
    touch ${prefix}.${extension}
    touch ${prefix}.csi
    touch ${prefix}.crai
    """
}

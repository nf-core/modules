// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARCASHLA_EXTRACT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        arcashla_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        extracted_reads_fastq: files("*.fq.gz"),
        log: file("*.log"),
        intermediate_sam: files("temp_files/**.sam", optional: true),
        intermediate_bam: files("temp_files/**.bam", optional: true),
        intermediate_sorted_bam: files("temp_files/**.sorted.bam", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def single = single_end ? "--single" : ""
    """
    arcasHLA \\
        extract \\
        ${arcashla_extract_args ?: ''} \\
        -t ${task.cpus} \\
        -o . \\
        --temp temp_files/ \\
        --log ${prefix}.log \\
        ${single} \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    def reads = single_end ? "${prefix}.extracted.fq.gz" : "${prefix}.extracted.1.fq.gz ${prefix}.extracted.2.fq.gz"
    """
    touch ${reads}
    touch ${prefix}.log
    """
}

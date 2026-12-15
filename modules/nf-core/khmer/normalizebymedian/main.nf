// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KHMER_NORMALIZEBYMEDIAN {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq_paired: Path?,
        fastq_unpaired: Path?,
        khmer_normalizebymedian_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
    )

    script:
    def args = khmer_normalizebymedian_args ?: ''
    def prefix = output_prefix ?: "${id}_normalized"
    if (fastq_paired?.name == "${prefix}.fastq.gz") {
        error("KHMER_NORMALIZEBYMEDIAN: The output file name must be different from the input file name. Please set a different prefix.")
    }
    if (fastq_unpaired?.name == "${prefix}.fastq.gz") {
        error("KHMER_NORMALIZEBYMEDIAN: The output file name must be different from the input file name. Please set a different prefix.")
    }
    def paired = fastq_paired ? "--paired" : ""
    def unpaired = fastq_unpaired ? "--unpaired ${fastq_unpaired}" : ""
    def input_sequence_filename = fastq_paired ? fastq_paired : fastq_unpaired
    """
    normalize-by-median.py \\
        -M ${task.memory.toGiga()}e9 \\
        --gzip ${args} \\
        -o ${prefix}.fastq.gz \\
        ${paired} \\
        ${unpaired} \\
        ${input_sequence_filename}
    """

    stub:
    def prefix = output_prefix ?: "${id}_normalized"
    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}

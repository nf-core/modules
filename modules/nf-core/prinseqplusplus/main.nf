// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRINSEQPLUSPLUS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        prinseqplusplus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        good_reads: files("*_good_out*.fastq.gz"),
        single_reads: files("*_single_out*.fastq.gz", optional: true),
        bad_reads: files("*_bad_out*.fastq.gz", optional: true),
        log: file("*.log"),
    )

    script:
    def args = prinseqplusplus_args ?: ''
    def prefix = output_prefix ?: id

    if (single_end) {
        """
        prinseq++ \\
            -threads ${task.cpus} \\
            -fastq ${reads.join(' ')} \\
            -out_name ${prefix} \\
            -out_gz \\
            -VERBOSE 1 \\
            ${args} \\
            | tee ${prefix}.log
        """
    }
    else {
        """
        prinseq++ \\
            -threads ${task.cpus} \\
            -fastq ${reads[0]} \\
            -fastq2 ${reads[1]} \\
            -out_name ${prefix} \\
            -out_gz \\
            -VERBOSE 1 \\
            ${args} \\
            | tee ${prefix}.log
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_good_out.fastq.gz
    touch ${prefix}.log
    """
}

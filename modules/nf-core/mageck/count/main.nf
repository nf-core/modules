// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAGECK_COUNT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputfile: List<Path>,
        library: Path,
        mageck_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        count: file("*count.txt"),
        norm: file("*.count_normalized.txt"),
    )

    script:
    def args = mageck_count_args ?: ''
    def prefix = output_prefix ?: id
    def input_file = (inputfile.join(' ').endsWith(".fastq.gz")) ? "--fastq ${inputfile.join(' ')}" : "-k ${inputfile.join(' ')}"
    def sample_label = (inputfile.join(' ').endsWith(".fastq.gz") || inputfile.join(' ').endsWith(".fq.gz")) ? "--sample-label ${id}" : ''

    """
    mageck \\
        count \\
        ${args} \\
        -l ${library} \\
        -n ${prefix} \\
        ${sample_label} \\
        ${input_file}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.count.txt
    touch ${prefix}.count_normalized.txt
    """
}

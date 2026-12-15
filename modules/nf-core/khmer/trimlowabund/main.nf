// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KHMER_TRIMLOWABUND {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seq_file: Path,
        khmer_trimlowabund_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        trimmed: file("${output_path}")
    )

    script:
    def args = khmer_trimlowabund_args ?: ''
    def prefix = output_prefix ?: "${id}_trimmed"
    def avail_mem = 16
    if (!task.memory) {
        log.info('[KHMER_TRIMLOWABUND] Available memory not known - defaulting to 16GB. Specify process memory requirements to change this.')
        avail_mem = 16
    } else {
        avail_mem = task.memory.toGiga()
    }
    def file_ext = seq_file.name.replaceFirst(/\.gz$/, '').replaceFirst(/^[^\.]*\./, '')
    output_path = "${prefix}.${file_ext}"
    if (args ==~ '.*--gzip.*' || args ==~ '.*--bzip.*') {
        output_path = output_path + '.gz'
    }
    if (seq_file.name == output_path) {
        error("Output filename is the same as input filename. Please specify a different prefix.")
    }
    """
    trim-low-abund.py \\
        ${args} \\
        -M ${avail_mem}e9 \\
        --output ${output_path} \\
        ${seq_file}
    """

    stub:
    def args = khmer_trimlowabund_args ?: ''
    def prefix = output_prefix ?: "${id}_trimmed"
    def file_ext = seq_file.name.replaceFirst(/\.gz$/, '').replaceFirst(/^[^\.]*\./, '')
    output_path = "${prefix}.${file_ext}"
    if (args ==~ '.*--gzip.*' || args ==~ '.*--bzip.*') {
        output_path = output_path + '.gz'
    }
    if (seq_file.name == output_path) {
        error("Output filename is the same as input filename. Please specify a different prefix.")
    }
    """
    echo "" | gzip > ${output_path}
    """
}

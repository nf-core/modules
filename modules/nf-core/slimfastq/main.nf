// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SLIMFASTQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq: List<Path>,
        slimfastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sfq: files("*.sfq"),
    )

    script:
    def args = slimfastq_args ?: ''
    def prefix = output_prefix ?: id
    if (single_end) {
        """
        gzip -d -c '${fastq.join(' ')}' | slimfastq \\
            ${args} \\
            -f '${prefix}.sfq'
        """
    }
    else {
        """
        gzip -d -c '${fastq[0]}' | slimfastq \\
            ${args} \\
            -f '${prefix}_1.sfq'

        gzip -d -c '${fastq[1]}' | slimfastq \\
            ${args} \\
            -f '${prefix}_2.sfq'
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sfq
    """
}

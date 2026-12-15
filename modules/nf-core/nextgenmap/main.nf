// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NEXTGENMAP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        nextgenmap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = nextgenmap_args ?: ''
    def prefix = output_prefix ?: id
    def threads = task.cpus

    if (single_end) {
        """
        ngm \\
            -r ${fasta} \\
            -q ${reads.join(' ')} \\
            -t ${threads} \\
            --bam \\
            -o ${prefix}.bam \\
            ${args}
        """
    }
    else {
        """
        ngm \\
            -r ${fasta} \\
            -1 ${reads[0]} \\
            -2 ${reads[1]} \\
            -t ${threads} \\
            --bam \\
            -o ${prefix}.bam \\
            ${args}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}

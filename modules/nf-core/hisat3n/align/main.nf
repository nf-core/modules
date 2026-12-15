// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HISAT3N_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        hisat3n_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sam: file("*.sam"),
        summary: file("*.log")
    )

    script:
    def args = hisat3n_align_args ?: ''
    def prefix = output_prefix ?: id

    if (single_end) {
        """
        INDEX=`find -L ./ -name "*.3n.*.1.ht2" | sed 's/\\.3n\\..*\\.1\\.ht2\$//' | head -1`
        hisat-3n \\
            -x \$INDEX \\
            -U ${reads.join(' ')} \\
            -S ${prefix}.sam \\
            --summary-file ${prefix}.hisat3n.summary.log \\
            --threads ${task.cpus} \\
            ${args}
        """
    } else {
        """
        INDEX=`find -L ./ -name "*.3n.*.1.ht2" | sed 's/\\.3n\\..*\\.1\\.ht2\$//' | head -1`
        hisat-3n \\
            -x \$INDEX \\
            -1 ${reads[0]} \\
            -2 ${reads[1]} \\
            -S ${prefix}.sam \\
            --summary-file ${prefix}.hisat3n.summary.log \\
            --threads ${task.cpus} \\
            ${args}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sam
    touch ${prefix}.hisat3n.summary.log
    """
}

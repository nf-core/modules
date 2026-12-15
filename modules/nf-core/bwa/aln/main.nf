// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWA_ALN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        bwa_aln_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sai: files("*.sai"),
    )

    script:
    def args = bwa_aln_args ?: ''
    def prefix = output_prefix ?: id

    if (single_end) {
        """
        INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

        bwa aln \\
            ${args} \\
            -t ${task.cpus} \\
            -f ${prefix}.sai \\
            \$INDEX \\
            ${reads.join(' ')}
        """
    }
    else {
        """
        INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

        bwa aln \\
            ${args} \\
            -t ${task.cpus} \\
            -f ${prefix}.1.sai \\
            \$INDEX \\
            ${reads[0]}

        bwa aln \\
            ${args} \\
            -t ${task.cpus} \\
            -f ${prefix}.2.sai \\
            \$INDEX \\
            ${reads[1]}
        """
    }

    stub:
    def prefix = output_prefix ?: id

    if (single_end) {
        """
        touch ${prefix}.sai
        """
    }
    else {
        """
        touch ${prefix}.1.sai
        touch ${prefix}.2.sai
        """
    }
}

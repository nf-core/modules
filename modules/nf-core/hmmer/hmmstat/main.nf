// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_HMMSTAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hmm: Path,
        hmmer_hmmstat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("${prefix}.hmmstat.txt"),
    )

    script:
    def args = hmmer_hmmstat_args ?: ''
    prefix = output_prefix ?: id
    """
    hmmstat \\
        ${args} \\
        ${hmm} \\
        > ${prefix}.hmmstat.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.hmmstat.txt
    """
}

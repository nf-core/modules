// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_DEREPLICATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        vsearch_dereplicate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fasta"),
        clustering: file("${prefix}.uc"),
        log: file("${prefix}.log"),
    )

    script:
    def args = vsearch_dereplicate_args ?: ''
    prefix = output_prefix ?: "${id}.derep"
    """
    vsearch \\
        --derep_fulllength ${fasta} \\
        ${args} \\
        --relabel "${prefix}." \\
        --uc ${prefix}.uc \\
        --output ${prefix}.fasta 2>&1 | tee ${prefix}.log
    """

    stub:
    prefix = output_prefix ?: "${id}.derep"
    """
    touch ${prefix}.fasta
    touch ${prefix}.uc
    touch ${prefix}.log
    """
}

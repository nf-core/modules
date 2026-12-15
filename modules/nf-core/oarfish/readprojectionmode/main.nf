// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OARFISH_READPROJECTIONMODE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path,
        annotation: Path,
        seq_tech: String,
        oarfish_readprojectionmode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        quant: file("${prefix}.quant"),
        meta_info: file("${prefix}.meta_info.json"),
        ambig_info: file("${prefix}.ambig_info.tsv"),
        infreps: file("${prefix}.infreps.pq", optional: true),
        prob: file("${prefix}.prob.lz4", optional: true),
    )

    script:
    def args = oarfish_readprojectionmode_args ?: ''
    prefix = output_prefix ?: id

    """
    oarfish \\
        --reads ${reads} \\
        --genome ${fasta} \\
        --annotation ${annotation} \\
        --seq-tech ${seq_tech} \\
        -o ${prefix} \\
        --threads ${task.cpus} \\
        --verbose \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.quant
    touch ${prefix}.ambig_info.tsv
    touch ${prefix}.infreps.pq
    touch ${prefix}.prob.lz4
    touch ${prefix}.meta_info.json
    """
}

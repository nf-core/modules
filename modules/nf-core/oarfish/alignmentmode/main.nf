// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OARFISH_ALIGNMENTMODE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        oarfish_alignmentmode_args: String?,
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
    def args = oarfish_alignmentmode_args ?: ''
    prefix = output_prefix ?: id

    """
    oarfish \\
        --alignments ${bam} \\
        --output ${prefix} \\
        --threads ${task.cpus} \\
        --filter-group no-filters \\
        --model-coverage \\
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

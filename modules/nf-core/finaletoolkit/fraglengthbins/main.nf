// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_FRAGLENGTHBINS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        finaletoolkit_fraglengthbins_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.frag_len.tsv"),
        png: file("*_hist.png"),
    )

    script:
    def args = finaletoolkit_fraglengthbins_args ?: ''
    def prefix = output_prefix ?: id
    """
    finaletoolkit \\
        frag-length-bins \\
        ${bam} \\
        ${args} \\
        --histogram-path ${prefix}_hist.png \\
        -o "${prefix}.frag_len.tsv"
    """

    stub:
    def args = finaletoolkit_fraglengthbins_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.frag_len.tsv
    touch ${prefix}_hist.png
    """
}

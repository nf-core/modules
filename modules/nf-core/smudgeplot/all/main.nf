// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SMUDGEPLOT_ALL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        smu: Path,
        smudgeplot_all_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: files("*.png"),
        centrality_txt: file("*_centralities.txt"),
        smudge_report: file("*.smudge_report.tsv"),
        sma: file("*.sma"),
    )

    script:
    def args = smudgeplot_all_args ?: ''
    def prefix = output_prefix ?: id

    // Export HOME to avoid issues with MATPLOTLIB needing a
    // writable config directory
    //     export HOME=\$PWD/nxf_home
    """
    export HOME=\$PWD/nxf_home

    smudgeplot all \\
        ${args} \\
        -o ${prefix} \\
        ${smu}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    touch ${prefix}_centralities.txt
    touch ${prefix}.smudge_report.tsv
    touch ${prefix}.sma
    """
}

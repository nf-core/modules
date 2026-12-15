// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SMUDGEPLOT_HETMERS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastk_table: List<Path>,
        smudgeplot_hetmers_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fastk_table, "ktab_dir/*"

    output:
    record(
        id: id,
        kmer_cov: file("*.smu"),
    )

    script:
    def args = smudgeplot_hetmers_args ?: ''
    def prefix = output_prefix ?: id

    """
    smudgeplot hetmers \\
        ${args} \\
        -o ${prefix} \\
        ${fastk_table.find { path -> path.name.endsWith(".ktab") }}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.smu
    """
}

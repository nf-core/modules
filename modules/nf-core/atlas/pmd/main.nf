// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATLAS_PMD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        pool_rg_txt: Path?,
        fasta: Path,
        fai: Path,
        atlas_pmd_args: String?
    )

    output:
    record(
        id: id,
        empiric: file("*_PMD_input_Empiric.txt"),
        exponential: file("*_PMD_input_Exponential.txt"),
        counts: file("*_PMD_Table_counts.txt"),
        table: file("*_PMD_Table.txt"),
    )

    script:
    def pool_rg_txt_cmd = pool_rg_txt ? "poolReadGroups=${pool_rg_txt}" : ""
    """
    atlas \\
        ${pool_rg_txt_cmd} \\
        task=PMD \\
        bam=${bam} \\
        fasta=${fasta} \\
        ${atlas_pmd_args ?: ''}
    """

    stub:
    def prefix = bam.baseName
    """
    touch ${prefix}_PMD_input_Empiric.txt
    touch ${prefix}_PMD_input_Exponential.txt
    touch ${prefix}_PMD_Table_counts.txt
    touch ${prefix}_PMD_Table.txt
    """
}

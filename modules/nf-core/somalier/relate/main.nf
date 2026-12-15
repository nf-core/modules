// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOMALIER_RELATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        extract: List<Path>,
        ped: Path?,
        sample_groups: Path?,
        sites: Path?,
        somalier_relate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
        pairs_tsv: file("*.pairs.tsv"),
        samples_tsv: file("*.samples.tsv"),
    )

    script:
    def args = somalier_relate_args ?: ''
    def input_list = extract.join(' ')
    def prefix = output_prefix ?: id
    def sample_groups_command = sample_groups ? "-g ${sample_groups}" : ""
    def ped_command = ped ? "-p ${ped}" : ""
    def sites_command = sites ? "-s ${sites}" : ""

    """
    somalier relate \\
        -o ${prefix} \\
        ${input_list} \\
        ${args} \\
        ${sample_groups_command} \\
        ${ped_command} \\
        ${sites_command}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.html
    touch ${prefix}.pairs.tsv
    touch ${prefix}.samples.tsv
    """
}

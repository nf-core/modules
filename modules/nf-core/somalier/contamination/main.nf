// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOMALIER_CONTAMINATION {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        extract: List<Path>,
        sites: Path,
        somalier_contamination_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        samples_tsv: file("*.samples.tsv"),
        pairs_tsv: file("*.pairs.tsv"),
    )

    script:
    def args = somalier_contamination_args ?: ''
    def prefix = output_prefix ?: id
    """
    somalier contamination \\
        --sites ${sites} \\
        --output ${prefix} \\
        ${args} \\
        ${extract.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.samples.tsv
    touch ${prefix}.pairs.tsv
    """
}

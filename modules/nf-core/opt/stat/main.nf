// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPT_STAT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        probe_targets: Path,
        fwd_oriented_probes: Path,
        gene_synonyms: Path?,
        opt_stat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file("${prefix}/collapsed_summary.tsv"),
    )

    script:
    def args = opt_stat_args ?: ''
    prefix = output_prefix ?: id

    def synonyms = gene_synonyms != null ? "-s ${gene_synonyms}" : ""

    """
    opt \\
        -o ${prefix} \\
        stat \\
        -i ${probe_targets} \\
        -q ${fwd_oriented_probes} \\
        ${synonyms} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch "${prefix}/collapsed_summary.tsv"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIDK_EXPLORE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        tidk_explore_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        explore_tsv: file("*.tidk.explore.tsv"),
        top_sequence: file("*.top.sequence.txt", optional: true),
    )

    script:
    def args = tidk_explore_args ?: ''
    def prefix = output_prefix ?: id
    """
    tidk \\
        explore \\
        ${args} \\
        ${fasta} \\
        > ${prefix}.tidk.explore.tsv

    [[ \$(cat ${prefix}.tidk.explore.tsv | wc -l) -gt 1 ]] \\
        && cat \\
        ${prefix}.tidk.explore.tsv \\
        | sed -n 2p \\
        | awk '{print \$1;}' \\
        > ${prefix}.top.sequence.txt \\
        || echo "No sequence identified"

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tidk.explore.tsv
    touch ${prefix}.top.sequence.txt

    """
}

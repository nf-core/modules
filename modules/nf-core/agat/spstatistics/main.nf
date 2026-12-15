// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPSTATISTICS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        agat_spstatistics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats_txt: file("*.txt"),
    )

    script:
    def args = agat_spstatistics_args ?: ''
    def prefix = output_prefix ?: id
    """
    agat_sp_statistics.pl \\
        --gff ${gff} \\
        --output ${prefix}.stats.txt \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.stats.txt
    """
}

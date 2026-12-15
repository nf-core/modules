// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_PARSE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        chromsizes: Path,
        pairtools_parse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pairsam: file("*.pairsam.gz"),
        stat: file("*.pairsam.stat"),
    )

    script:
    def args = pairtools_parse_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools \\
        parse \\
        -c ${chromsizes} \\
        ${args} \\
        --output-stats ${prefix}.pairsam.stat \\
        -o ${prefix}.pairsam.gz \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.pairsam.gz
    touch ${prefix}.pairsam.stat
    """
}

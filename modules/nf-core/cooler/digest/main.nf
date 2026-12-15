// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_DIGEST {
    tag "${fasta}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        chromsizes: Path,
        enzyme: String,
        cooler_digest_args: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = cooler_digest_args ?: ''
    """
    cooler digest \\
        ${args} \\
        -o "${fasta.baseName}_${enzyme.replaceAll(/[^0-9a-zA-Z]+/, '_')}.bed" \\
        ${chromsizes} \\
        ${fasta} \\
        ${enzyme}
    """

    stub:
    """
    touch "${fasta.baseName}_${enzyme.replaceAll(/[^0-9a-zA-Z]+/, '_')}.bed"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMCOPY_GENERATEMAP {
    tag "${fasta}"
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        hmmcopy_generatemap_args: String?
    )

    output:
    record(
        id: id,
        bigwig: file("*.bw"),
    )

    script:
    def args = hmmcopy_generatemap_args ?: ''
    """
    # build required indexes
    generateMap.pl -b \
        ${args} \
        ${fasta}

    # run
    generateMap.pl \
        ${args} \
        ${fasta}
    """

    stub:
    """
    touch ${fasta}.map.bw
    """
}

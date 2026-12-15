// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMETH_INDEX {
    tag "${fasta}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        use_mem2: Boolean
    )

    stage:
    stageAs fasta, 'BwamethIndex/'

    output:
    record(
        id: id,
        index: file('BwamethIndex', type: 'dir'),
    )

    script:
    def index_cmd = use_mem2 ? "index-mem2" : "index"
    """
    bwameth.py ${index_cmd} ${fasta}

    rm ${fasta}
    """

    stub:
    """
    rm ${fasta}

    mkdir -p BwamethIndex/
    touch BwamethIndex/genome.fasta.bwameth.c2t
    touch BwamethIndex/genome.fasta.bwameth.c2t.amb
    touch BwamethIndex/genome.fasta.bwameth.c2t.ann
    touch BwamethIndex/genome.fasta.bwameth.c2t.bwt
    touch BwamethIndex/genome.fasta.bwameth.c2t.pac
    touch BwamethIndex/genome.fasta.bwameth.c2t.sa
    """
}

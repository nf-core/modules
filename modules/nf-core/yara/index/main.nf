// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process YARA_INDEX {
    tag "${fasta}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        yara_index_args: String?
    )

    output:
    record(
        id: id,
        index: files("${fasta.name}*"),
    )

    script:
    def args = yara_index_args ?: ''

    """
    yara_indexer \\
        ${fasta} \\
        -o ${fasta} \\
        ${args}
    """

    stub:
    """
    touch ${fasta}.lf.{drp,drs,drv,pst}
    touch ${fasta}.rid.{concat,limits}
    touch ${fasta}.sa.{ind,len,val}
    touch ${fasta}.txt.{concat,limits,size}
    """
}

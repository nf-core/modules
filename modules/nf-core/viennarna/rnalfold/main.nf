// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIENNARNA_RNALFOLD {
    tag '$rna_fastq'
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        viennarna_rnalfold_args: String?
    )

    output:
    record(
        id: id,
        rnalfold_txt: file("*.lfold"),
    )

    script:
    def args = viennarna_rnalfold_args ?: ''
    """
    RNALfold \\
        ${args} \\
        --infile=${fasta} \\
        --outfile=${fasta.baseName}.lfold
    """

    stub:
    """
    touch ${fasta.baseName}.lfold
    touch ${fasta}.ps
    """
}

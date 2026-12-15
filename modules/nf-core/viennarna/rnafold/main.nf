// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIENNARNA_RNAFOLD {
    tag '$rna_fastq'
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        viennarna_rnafold_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rnafold_txt: file("*.fold"),
        rnafold_ps: files("*.ps"),
    )

    script:
    def args = viennarna_rnafold_args ?: ''
    def prefix = output_prefix ?: id ?: "${fasta.getName()}"
    """
    RNAfold \\
        ${args} \\
        --jobs=${task.cpus} \\
        --infile=${fasta} \\
        --outfile=${prefix}.fold
    """

    stub:
    def prefix = output_prefix ?: id ?: "${fasta.getName()}"
    """
    touch ${prefix}.fold
    touch ${prefix}.ps
    """
}

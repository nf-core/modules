// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIENNARNA_RNACOFOLD {
    tag "${rnacofold_fasta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rnacofold_fasta: Path,
        viennarna_rnacofold_args: String?
    )

    output:
    record(
        id: id,
        rnacofold_csv: file("*.csv"),
        rnacofold_ps: files("*.ps"),
    )

    script:
    def args = viennarna_rnacofold_args ?: ''
    """
    RNAcofold < ${rnacofold_fasta} \\
        --jobs=${task.cpus} \\
        --output-format="D" \\
        ${args} \\
        > ${rnacofold_fasta.baseName}.csv
    """

    stub:
    """
    touch ${rnacofold_fasta.baseName}.csv
    touch ${rnacofold_fasta.baseName}.ps
    """
}

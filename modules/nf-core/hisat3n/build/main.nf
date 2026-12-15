// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HISAT3N_BUILD {
    tag "${fasta}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        hisat3n_build_args: String?
    )

    output:
    record(
        id: id,
        index: file("hisat3n", type: 'dir'),
    )

    script:
    def args = hisat3n_build_args ?: ''
    """
    mkdir hisat3n
    hisat-3n-build \\
        -p ${task.cpus} \\
        ${args} \\
        ${fasta} \\
        hisat3n/${fasta.baseName}
    """

    stub:
    """
    mkdir hisat3n
    """
}

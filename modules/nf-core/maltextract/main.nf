// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MALTEXTRACT {

    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rma6: List<Path>,
        taxon_list: Path,
        ncbi_dir: Path,
        maltextract_args: String?
    )

    output:
    record(
        id: id,
        results: file("results", type: 'dir'),
    )

    script:
    def args = maltextract_args ?: ''
    """
    MaltExtract \\
        -Xmx${task.memory.toGiga()}g \\
        -p ${task.cpus} \\
        -i ${rma6.join(' ')} \\
        -t ${taxon_list} \\
        -r ${ncbi_dir} \\
        -o results/ \\
        ${args}
    """

    stub:
    """
    mkdir -p results
    """
}

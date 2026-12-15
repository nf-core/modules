// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROTEINORTHO {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta_files: List<Path>,
        proteinortho_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta_files, '?/*'

    output:
    record(
        id: id,
        orthologgroups: file("${prefix}.proteinortho.tsv"),
        orthologgraph: file("${prefix}.proteinortho-graph"),
        blastgraph: file("${prefix}.blast-graph"),
    )

    script:
    def args = proteinortho_args ?: ''
    prefix = output_prefix ?: id
    def fasta_sorted = fasta_files.toSorted { a, b -> a.name <=> b.name }.join(' ')
    """
    export PERL_HASH_SEED=0 # Set seed for reproducibility
    proteinortho \\
        ${args} \\
        -cpus=${task.cpus} \\
        -project=${prefix} \\
        ${fasta_sorted}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.proteinortho.tsv
    touch ${prefix}.proteinortho-graph
    touch ${prefix}.blast-graph
    """
}

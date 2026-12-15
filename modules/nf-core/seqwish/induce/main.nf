// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQWISH_INDUCE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        paf: List<Path>,
        fasta: Path,
        seqwish_induce_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("*.gfa"),
    )

    script:
    def args = seqwish_induce_args ?: ''
    def prefix = output_prefix ?: id
    def input = paf.join(',') // this ensures that we can actually input a
    // comma-separated list of PAF files as required by
    // https://github.com/nf-core/pangenome. If one wants to use this,
    // ensure that you put a ".collect()" behind your channel.
    // See https://github.com/nf-core/pangenome/blob/34149c6cdc19bce3a7b99f97c769d8986a8d429b/main.nf#L543
    // for an example.
    """
    seqwish \\
        --threads ${task.cpus} \\
        --paf-alns=${input} \\
        --seqs=${fasta} \\
        --gfa=${prefix}.gfa \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gfa
    """
}

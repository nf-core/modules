// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_COMBINE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        clusters: List<Path>,
        autocycler_combine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("combine/${prefix}/consensus_assembly.fasta"),
        gfa: file("combine/${prefix}/consensus_assembly.gfa"),
        stats: file("combine/${prefix}/consensus_assembly.yaml"),
    )

    script:
    def args = autocycler_combine_args ?: ''
    prefix = output_prefix ?: id
    """
    autocycler combine \\
        ${args} \\
        -i ${clusters.join(' ')} \\
        -a combine

    mkdir combine/${prefix}
    mv combine/consensus_assembly.fasta combine/${prefix}/consensus_assembly.fasta
    mv combine/consensus_assembly.gfa combine/${prefix}/consensus_assembly.gfa
    mv combine/consensus_assembly.yaml combine/${prefix}/consensus_assembly.yaml
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p combine/${prefix}
    touch combine/${prefix}/consensus_assembly.{fasta,gfa,yaml}
    """
}

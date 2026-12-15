// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MINIASM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        paf: Path,
        miniasm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("*.gfa.gz"),
        assembly: file("*.fasta.gz"),
    )

    script:
    def args = miniasm_args ?: ''
    def prefix = output_prefix ?: id
    """
    miniasm \\
        ${args} \\
        -f ${reads} \\
        ${paf} > \\
        ${prefix}.gfa

    awk '/^S/{print ">"\$2"\\n"\$3}' "${prefix}.gfa" | fold > ${prefix}.fasta

    gzip -n ${prefix}.gfa
    gzip -n ${prefix}.fasta

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.gfa.gz
    echo "" | gzip > ${prefix}.fasta.gz

    """
}

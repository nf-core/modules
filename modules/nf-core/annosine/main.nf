// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNOSINE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mode: String,
        annosine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("${prefix}.log"),
        fa: file("${prefix}.fa", optional: true),
    )

    script:
    def args = annosine_args ?: ''
    prefix = output_prefix ?: "${id}_annosine"
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    AnnoSINE_v2 \\
        ${args} \\
        --threads ${task.cpus} \\
        ${mode} \\
        ${fasta} \\
        ${prefix} \\
        &> >(tee ${prefix}.log 2>&1)

    mv \\
        ${prefix}/Seed_SINE.fa \\
        ${prefix}.fa \\
        || echo 'AnnoSINE_v2 did not find SINE sequences. See log for details!'
    """

    stub:
    prefix = output_prefix ?: "${id}_annosine"
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.log
    touch ${prefix}.fa
    """
}

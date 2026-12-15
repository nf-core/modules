// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPT_FLIP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        probes_fasta: Path,
        ref_annot_gff: Path,
        ref_annot_fa: Path,
        opt_flip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fwd_oriented_fa: file("${prefix}/fwd_oriented.fa"),
    )

    script:
    def args = opt_flip_args ?: ''
    prefix = output_prefix ?: id

    """
    opt \\
        -o ${prefix} \\
        -p ${task.cpus} \\
        flip \\
        -i ${probes_fasta} \\
        -a ${ref_annot_gff} \\
        -f ${ref_annot_fa} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch "${prefix}/fwd_oriented.fa"
    """
}

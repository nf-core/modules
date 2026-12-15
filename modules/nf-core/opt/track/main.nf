// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPT_TRACK {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fwd_oriented_fa: Path,
        ref_annot_gff: Path,
        ref_annot_fa: Path,
        opt_track_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        probes2target: file("${prefix}/probe2targets.tsv"),
    )

    script:
    def args = opt_track_args ?: ''
    prefix = output_prefix ?: id

    """
    opt \\
        -o ${prefix} \\
        -p ${task.cpus} \\
        track \\
        -q ${fwd_oriented_fa} \\
        -a ${ref_annot_gff} \\
        -t ${ref_annot_fa} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch "${prefix}/probe2targets.tsv"
    """
}

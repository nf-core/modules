// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEROBA_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seroba_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}/${prefix}.tsv"),
        txt: file("${prefix}/detailed_serogroup_info.txt", optional: true),
    )

    script:
    def args = seroba_run_args ?: ''
    prefix = output_prefix ?: id
    """
    seroba \\
        runSerotyping \\
        ${reads.join(' ')} \\
        ${prefix} \\
        ${args}

    # Avoid name collisions
    mv ${prefix}/pred.tsv ${prefix}/${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.tsv
    """
}

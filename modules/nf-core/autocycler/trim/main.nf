// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_TRIM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        autocycler_trim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("trim/${prefix}/*.gfa"),
        stats: file("trim/${prefix}/*.yaml"),
    )

    script:
    def args = autocycler_trim_args ?: ''
    prefix = output_prefix ?: id
    """
    autocycler trim \\
        ${args} \\
        --threads ${task.cpus} \\
        -c .

    mkdir -p trim/${prefix}
    mv 2_trimmed.{gfa,yaml} trim/${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """

    mkdir -p trim/${prefix}
    touch trim/${prefix}/2_trimmed.gfa
    touch trim/${prefix}/2_trimmed.yaml
    """
}

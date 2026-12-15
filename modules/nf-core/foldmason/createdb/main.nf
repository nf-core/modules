// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDMASON_CREATEDB {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        structures: List<Path>,
        foldmason_createdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: files("${prefix}*"),
    )

    script:
    def args = foldmason_createdb_args ?: ''
    prefix = output_prefix ?: id
    """
    foldmason createdb \\
        ${structures.join(' ')} \\
        ${prefix} \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}{,_ca,_h,_ss}{,.dbtype,.index} ${prefix}.lookup ${prefix}.source
    """
}

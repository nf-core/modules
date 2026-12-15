// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_RESOLVE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        autocycler_resolve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bridged: file("resolve/${prefix}/${prefix}_3_bridged.gfa"),
        merged: file("resolve/${prefix}/${prefix}_4_merged.gfa"),
        resolved: file("resolve/${prefix}/${prefix}_5_final.gfa"),
    )

    script:
    def args = autocycler_resolve_args ?: ''
    prefix = output_prefix ?: id
    """
    autocycler resolve \\
        ${args} \\
        -c .

    mkdir resolve/${prefix} -p
    mv 3_bridged.gfa resolve/${prefix}/${prefix}_3_bridged.gfa
    mv 4_merged.gfa  resolve/${prefix}/${prefix}_4_merged.gfa
    mv 5_final.gfa   resolve/${prefix}/${prefix}_5_final.gfa
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p resolve/${prefix}
    touch resolve/${prefix}/${prefix}_3_bridged.gfa
    touch resolve/${prefix}/${prefix}_4_merged.gfa
    touch resolve/${prefix}/${prefix}_5_final.gfa
    """
}

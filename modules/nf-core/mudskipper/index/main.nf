// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUDSKIPPER_INDEX {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("${prefix}/", type: 'dir'),
    )

    script:
    prefix = output_prefix ?: id
    """
    export RUST_BACKTRACE=full
    mudskipper \\
        index \\
        --gtf ${gtf} \\
        --dir-index ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    touch ${prefix}/gtf.{exon,len,map,name}
    """
}

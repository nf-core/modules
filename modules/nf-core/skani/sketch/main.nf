// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKANI_SKETCH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        skani_sketch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sketch_dir: file(prefix, type: 'dir'),
        sketch: file("${prefix}/${fasta.name}.sketch"),
        markers: file("${prefix}/markers.bin"),
    )

    script:
    def args = skani_sketch_args ?: ''
    prefix = output_prefix ?: id
    """
    skani \\
        sketch \\
            ${fasta} \\
            -o ${prefix} \\
            -t ${task.cpus} \\
            ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${fasta}.sketch
    touch ${prefix}/markers.bin
    """
}

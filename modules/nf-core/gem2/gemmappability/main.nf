// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEM2_GEMMAPPABILITY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index: Path,
        read_length: String,
        gem2_gemmappability_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        map: file("*.mappability"),
    )

    script:
    def args = gem2_gemmappability_args ?: ''
    def prefix = output_prefix ?: id
    """
    gem-mappability \\
        -I ${index} \\
        -o ${prefix} \\
        -l ${read_length} \\
        -T ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.mappability
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEM2_GEM2BEDMAPPABILITY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        map: Path,
        index: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedgraph: file("*.bg"),
        sizes: file("*.sizes"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    gem-2-bed mappability \\
        --input ${map} \\
        --index ${index} \\
        --output ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bg
    touch ${prefix}.sizes
    """
}

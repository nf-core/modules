// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOMER_MAKEUCSCFILE {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tagDir: Path,
        homer_makeucscfile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedGraph: file("*.bedGraph.gz"),
    )

    script:
    def args = homer_makeucscfile_args ?: ''
    def prefix = output_prefix ?: id
    """
    makeUCSCfile \\
        ${tagDir} \\
        -o ${prefix}.bedGraph \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bedGraph.gz
    """
}

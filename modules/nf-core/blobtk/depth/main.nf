// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLOBTK_DEPTH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        index: Path,
        blobtk_depth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file('*.regions.bed.gz'),
    )

    script:
    def args = blobtk_depth_args ?: ''
    def prefix = output_prefix ?: id
    """
    blobtk depth \\
        -b ${bam} \\
        ${args} \\
        -O ${prefix}.regions.bed.gz \\
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.regions.bed.gz
    """
}

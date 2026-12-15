// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBSV_DISCOVER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        pbsv_discover_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svsig: file("*.svsig.gz"),
    )

    script:
    def args = pbsv_discover_args ?: ''
    def prefix = output_prefix ?: id
    """
    pbsv \\
        discover \\
        ${args} \\
        ${bam} \\
        ${prefix}.svsig.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.svsig.gz
    """
}

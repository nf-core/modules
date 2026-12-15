// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSHBIO_EXPORTSEGMENTS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        dshbio_exportsegments_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa.gz"),
    )

    script:
    def args = dshbio_exportsegments_args ?: ''
    def prefix = output_prefix ?: id
    """
    dsh-bio \\
        export-segments \\
        ${args} \\
        -i ${gfa} \\
        -o ${prefix}.fa.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.fa.gz
    """
}

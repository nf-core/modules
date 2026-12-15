// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSHBIO_FILTERGFF3 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        dshbio_filtergff3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff3: file("*.gff3.gz"),
    )

    script:
    def args = dshbio_filtergff3_args ?: ''
    def prefix = output_prefix ?: id
    """
    dsh-bio \\
        filter-gff3 \\
        ${args} \\
        -i ${gff3} \\
        -o ${prefix}.gff3.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.gff3.gz
    """
}

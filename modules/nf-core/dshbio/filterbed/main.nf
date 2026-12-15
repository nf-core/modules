// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSHBIO_FILTERBED {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        dshbio_filterbed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz"),
    )

    script:
    def args = dshbio_filterbed_args ?: ''
    def prefix = output_prefix ?: id
    """
    dsh-bio \\
        filter-bed \\
        ${args} \\
        -i ${bed} \\
        -o ${prefix}.bed.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bed.gz
    """
}

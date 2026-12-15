// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSHBIO_SPLITBED {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        dshbio_splitbed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: files("*.bed.gz"),
    )

    script:
    def args = dshbio_splitbed_args ?: ''
    def prefix = output_prefix ?: id
    """
    dsh-bio \\
        split-bed \\
        ${args} \\
        -p ${prefix} \\
        -s '.bed.gz' \\
        -i ${bed}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}0.bed.gz
    echo "" | gzip > ${prefix}1.bed.gz
    """
}

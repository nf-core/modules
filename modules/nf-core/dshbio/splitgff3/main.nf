// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSHBIO_SPLITGFF3 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        dshbio_splitgff3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff3: files("*.gff3.gz"),
    )

    script:
    def args = dshbio_splitgff3_args ?: ''
    def prefix = output_prefix ?: id
    """
    dsh-bio \\
        split-gff3 \\
        ${args} \\
        -p ${prefix} \\
        -s '.gff3.gz' \\
        -i ${gff3}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.gff3.gz
    """
}

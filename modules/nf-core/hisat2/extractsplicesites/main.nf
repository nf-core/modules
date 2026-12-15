// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HISAT2_EXTRACTSPLICESITES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        hisat2_extractsplicesites_args: String?
    )

    output:
    record(
        id: id,
        txt: file("*.splice_sites.txt"),
    )

    script:
    def args = hisat2_extractsplicesites_args ?: ''
    """
    hisat2_extract_splice_sites.py \\
        ${args} \\
        ${gtf} \\
        > ${gtf.baseName}.splice_sites.txt
    """

    stub:
    """
    touch ${gtf.baseName}.splice_sites.txt
    """
}

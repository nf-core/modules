// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAFTOOLS_SAM2PAF {
    tag id
    label 'process_low'

    // Note: the versions here need to match the versions used in the mulled container below and minimap2/index
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        paf: file("*.paf"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    samtools view -h ${bam} | paftools.js sam2paf - > ${prefix}.paf
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.paf
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VELOCYTO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    stageInMode 'copy'

    input:
    record(
        id: String,
        barcodes: Path,
        bam: Path,
        sorted_bam: Path,
        gtf: Path,
        velocyto_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        loom: tuple(file("*.loom"), file("*.velocyto.log")),
    )

    script:
    def args = velocyto_args ?: ''
    def prefix = output_prefix ?: id
    """
    velocyto run \\
        ${args} \\
        -e ${id} \\
        -b ${barcodes} \\
        -o . \\
        ${bam} ${gtf} > ${prefix}.velocyto.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.loom
    touch ${prefix}.velocyto.log
    """
}

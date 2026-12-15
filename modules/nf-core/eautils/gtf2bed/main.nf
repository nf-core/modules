// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EAUTILS_GTF2BED {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        eautils_gtf2bed_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/gtf2bed.pl", checkIfExists: true), 'gtf2bed.pl'

    output:
    record(
        id: id,
        bed: file("${prefix}.bed"),
    )

    script:
    prefix = output_prefix ?: id
    def args = eautils_gtf2bed_args ?: ''
    """
    ./gtf2bed.pl '${args}' '${gtf.name}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}

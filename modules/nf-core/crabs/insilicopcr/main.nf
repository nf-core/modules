// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRABS_INSILICOPCR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        crabsdb: Path,
        crabs_insilicopcr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt"),
    )

    script:
    def args = crabs_insilicopcr_args ?: ''
    prefix = output_prefix ?: "${id}.insilicopcr"
    """
    crabs --in-silico-pcr \\
        --input ${crabsdb} \\
        --output ${prefix}.txt \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.insilicopcr"
    """
    touch ${prefix}.txt
    """
}

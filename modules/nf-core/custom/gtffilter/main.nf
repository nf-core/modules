// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_GTFFILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        fasta: Path?,
        custom_gtffilter_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/gtffilter.py", checkIfExists: true), 'gtffilter.py'

    output:
    record(
        id: id,
        gtf: file("${prefix}.${suffix}"),
    )

    script:
    def args = custom_gtffilter_args ?: ''
    prefix = output_prefix ?: id
    suffix = "gtf" + (gtf.extension == 'gz' ? '.gz' : '')
    """
    ./gtffilter.py '${fasta?.name ?: ''}' '${gtf.name}' '${prefix}.${suffix}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    suffix = "gtf" + (gtf.extension == 'gz' ? '.gz' : '')
    """
    touch ${prefix}.${suffix}
    """
}

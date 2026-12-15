// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_IDMERGER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        idxmls: List<Path>,
        openms_idmerger_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxml: file("*.idXML"),
    )

    script:
    def args = openms_idmerger_args ?: ''
    def prefix = output_prefix ?: id

    """
    IDMerger \\
        -in ${idxmls.join(' ')} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.idXML
    """
}

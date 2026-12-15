// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_IDRIPPER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        merged_idxml: Path,
        openms_idripper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxmls: files("*.idXML"),
    )

    script:
    def args = openms_idripper_args ?: ''

    """
    IDRipper \\
        -in ${merged_idxml} \\
        -out . \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_1.idXML
    touch ${prefix}_2.idXML
    """
}

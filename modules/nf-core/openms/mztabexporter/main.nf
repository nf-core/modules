// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_MZTABEXPORTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        in_file: Path,
        openms_mztabexporter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mztab: file("${prefix}.mzTab"),
    )

    script:
    def args = openms_mztabexporter_args ?: ''
    prefix = output_prefix ?: id
    """
    MzTabExporter \\
        -in ${in_file} \\
        -out ${prefix}.mzTab \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.mzTab
    """
}

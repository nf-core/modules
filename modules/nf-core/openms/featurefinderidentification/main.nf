// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_FEATUREFINDERIDENTIFICATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mzml: Path,
        id_int: Path,
        id_ext: Path?,
        out_type: String,
        openms_featurefinderidentification_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        features: file("${prefix}.${out_type}"),
    )

    script:
    def args = openms_featurefinderidentification_args ?: ''
    def id_ext_arg = id_ext ? "-id_ext ${id_ext}" : ''
    prefix = output_prefix ?: id
    """
    FeatureFinderIdentification \\
        -in ${mzml} \\
        -id ${id_int} \\
        ${id_ext_arg} \\
        -out ${prefix}.${out_type} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.${out_type}
    """
}

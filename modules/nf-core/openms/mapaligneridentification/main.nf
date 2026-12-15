// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_MAPALIGNERIDENTIFICATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        id_files: List<Path>,
        openms_mapaligneridentification_args: String?
    )

    output:
    record(
        id: id,
        trafoxml: files("*.trafoXML"),
    )

    script:
    def args = openms_mapaligneridentification_args ?: ''
    def trafo_out = id_files.collect { item -> "${item.baseName}.trafoXML" }.join(' ')
    """
    MapAlignerIdentification \\
        -in ${id_files.join(' ')} \\
        -trafo_out ${trafo_out} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def trafo_out = id_files.collect { item -> "${item.baseName}.trafoXML" }.join(' ')
    """
    touch ${trafo_out}
    """
}

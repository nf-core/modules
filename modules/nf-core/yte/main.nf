// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process YTE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        template: Path,
        map_file: Path?,
        map: Map<String, String>?,
        yte_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rendered: file("*.yaml"),
    )

    script:
    def args = yte_args ?: ''
    def prefix = output_prefix ?: id

    // Use map_file if provided, otherwise use map to create key=value pairs for mapping command
    def mapping_cmd = map_file ? "--variable-file ${map_file}" : "--variables " + (map ?: [:]).entrySet().collect { e -> "${e.key}=${e.value}" }.join(' ')
    """
    yte ${mapping_cmd} ${args} < ${template} > ${prefix}.yaml
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.yaml
    """
}

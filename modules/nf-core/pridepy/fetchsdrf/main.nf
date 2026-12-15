// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRIDEPY_FETCHSDRF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pride_id: String,
        pridepy_fetchsdrf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sdrf: file("${prefix}.sdrf.tsv"),
    )

    script:
    def args = pridepy_fetchsdrf_args ?: ''
    prefix = output_prefix ?: id
    """
    pridepy stream-files-metadata \\
        -a "${pride_id}" \\
        -o files_metadata.json \\
        ${args}

    # Check if SDRF is present in metadata and extract
    sdrf_name=\$(awk -F'"' '/"fileName" *: *"(sdrf\\.tsv|[^"]+\\.sdrf\\.tsv)"/ {print \$4; exit}' files_metadata.json)
    [ -n "\$sdrf_name" ] || { echo "ERROR: No SDRF file found for ${pride_id}" >&2; exit 1; }

    pridepy download-file-by-name \\
        -a "${pride_id}" \\
        -f "\$sdrf_name" \\
        -o . \\
        ${args}

    mv "\$sdrf_name" "${prefix}.sdrf.tsv"
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.sdrf.tsv
    """
}

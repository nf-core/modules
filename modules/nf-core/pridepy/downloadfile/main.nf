// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRIDEPY_DOWNLOADFILE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        file_name: String,
        pride_accession: String,
        pridepy_downloadfile_args: String?
    )

    output:
    record(
        id: id,
        file: file(file_name),
    )

    script:
    def args = pridepy_downloadfile_args ?: ''
    """
    pridepy download-file-by-name \\
        -a "${pride_accession}" \\
        -f "${file_name}" \\
        -o . \\
        ${args}

    # pridepy exits 0 even when the download fails, so fail explicitly on an empty file
    [ -s "${file_name}" ] || { echo "ERROR: Downloaded file ${file_name} is empty" >&2; exit 1; }
    """

    stub:
    """
    touch "${file_name}"
    """
}

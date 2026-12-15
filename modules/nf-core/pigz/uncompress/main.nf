// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PIGZ_UNCOMPRESS {
    tag id
    label 'process_low'
    //stageInMode 'copy' // this directive can be set in case the original input should be kept

    container 'quay.io/biocontainers/pigz:2.8'

    input:
    record(
        id: String,
        zip: Path,
        pigz_uncompress_args: String?
    )

    output:
    record(
        id: id,
        file: file(uncompressed_filename),
    )

    script:
    def args = pigz_uncompress_args ?: ''
    uncompressed_filename = zip.name.replaceFirst(/\.gz/, '')
    // calling pigz -f to make it follow symlinks
    """
    unpigz \\
        -p ${task.cpus} \\
        -fk \\
        ${args} \\
        ${zip}

    """

    stub:
    uncompressed_filename = zip.name.replaceFirst(/\.gz/, '')
    """
    touch ${uncompressed_filename}
    """
}

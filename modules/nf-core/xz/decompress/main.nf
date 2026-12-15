// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XZ_DECOMPRESS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive: Path,
        xz_decompress_args: String?
    )

    output:
    record(
        id: id,
        file: file(decompressed_file),
    )

    script:
    def args = xz_decompress_args ?: ''
    decompressed_file = "${archive}".replaceAll(".xz\$", "")
    """
    # Note 1: needs --stdout for xz --decompress to avoid two issues:
    #   1. xz: ${archive}: Is a symbolic link, skipping
    #   2. xz: ${archive}: Cannot set the file group: Operation not permitted
    # Note 2: using several threads in xz --decompress will only work on files that contain multiple blocks with size
    # information in block headers.  All files compressed in multi-threaded mode meet this condition.
    xz -T ${task.cpus} --decompress --stdout ${args} ${archive} > ${decompressed_file}
    """

    stub:
    def args = xz_decompress_args ?: ''
    decompressed_file = "${archive}".replaceAll(".xz\$", "")
    """
    echo "${args}"
    touch "${decompressed_file}"
    """
}

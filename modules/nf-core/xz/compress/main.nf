// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XZ_COMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        raw_file: Path,
        xz_compress_args: String?
    )

    output:
    record(
        id: id,
        archive: file(archive),
    )

    script:
    def args = xz_compress_args ?: ''
    archive = "${raw_file}" + ".xz"
    """
    # needs --stdout for xz to avoid the following issue:
    # xz: ${raw_file}: Is a symbolic link, skipping
    xz -T ${task.cpus} --stdout ${args} ${raw_file} > ${archive}
    """

    stub:
    def args = xz_compress_args ?: ''
    archive = "${raw_file}" + ".xz"
    """
    echo "${args}"
    touch "${archive}"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PIGZ_COMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        raw_file: Path,
        pigz_compress_args: String?
    )

    output:
    record(
        id: id,
        archive: file(archive),
    )

    script:
    def args = pigz_compress_args ?: ''
    archive = "${raw_file}" + ".gz"
    """
    # Note: needs --stdout for pigz to avoid the following issue:
    #   pigz: skipping: ${raw_file} is a symbolic link
    pigz --processes ${task.cpus} --stdout --force ${args} ${raw_file} > ${archive}
    """

    stub:
    archive = "${raw_file}" + ".gz"
    """
    echo "" | gzip > ${archive}
    """
}

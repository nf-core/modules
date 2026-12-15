// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        compress_type: String,
        tar_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        archive: file("*.tar${compress_type}"),
    )

    script:
    def args = tar_args ?: ''
    def prefix = output_prefix ?: id
    def valid_compress_types = ['.bz2', '.xz', '.lz', '.lzma', '.lzo', '.zst', '.gz', '']
    def compress_flag = ''
    if (compress_type == '.bz2') {
        compress_flag = '--bzip2'
    }
    else if (compress_type == '.xz') {
        compress_flag = '--xz'
    }
    else if (compress_type == '.lz') {
        compress_flag = '--lzip'
    }
    else if (compress_type == '.lzma') {
        compress_flag = '--lzma'
    }
    else if (compress_type == '.lzo') {
        compress_flag = '--lzop'
    }
    else if (compress_type == '.zst') {
        compress_flag = '--zstd'
    }
    else if (compress_type == '.gz') {
        compress_flag = '--gzip'
    }
    else if (compress_type == '') {
        compress_flag = ''
    }
    else {
        error("ERROR: Invalid compress_type: ${compress_type} for TAR. Set as empty string for no compression. Compression options: ${valid_compress_types.join(", ")}")
    }

    """
    tar \\
        -c \\
        -h \\
        ${compress_flag} \\
        ${args} \\
        -f ${prefix}.tar${compress_type} \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.tar.gz
    """
}

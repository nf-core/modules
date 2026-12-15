// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GUNZIP {
    tag "${archive}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        archive: Path,
        gunzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gunzip: file("${gunzip_name}"),
    )

    script:
    def args = gunzip_args ?: ''
    def nameWithoutGz = archive.extension == 'gz' ? archive.baseName : archive.name
    def extension = nameWithoutGz.contains('.') ? nameWithoutGz.replaceFirst(/.*\./, '') : ''
    def name = nameWithoutGz.replaceFirst(/\.[^.]*$/, '')
    def prefix = output_prefix ?: name
    gunzip_name = prefix + ".${extension}"
    """
    # Not calling gunzip itself because it creates files
    # with the original group ownership rather than the
    # default one for that user / the work directory
    gzip \\
        -cd \\
        ${args} \\
        ${archive} \\
        > ${gunzip_name}
    """

    stub:
    def nameWithoutGz = archive.extension == 'gz' ? archive.baseName : archive.name
    def extension = nameWithoutGz.contains('.') ? nameWithoutGz.replaceFirst(/.*\./, '') : ''
    def name = nameWithoutGz.replaceFirst(/\.[^.]*$/, '')
    def prefix = output_prefix ?: name
    gunzip_name = prefix + ".${extension}"
    """
    touch ${gunzip_name}
    """
}

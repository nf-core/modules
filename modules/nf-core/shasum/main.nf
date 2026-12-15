// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHASUM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files: List<Path>,
        as_separate_files: Boolean,
        shasum_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        checksum: files("*.sha256"),
    )

    script:
    def args = shasum_args ?: ''
    def prefix = output_prefix ?: id
    // will only use when as_separate_files = false
    if (as_separate_files) {
        """
        find -L * -maxdepth 0 -type f \\
            ! -name '*.sha256' \\
            -exec sh -c 'sha256sum ${args} "\$1" > "\$1.sha256"' _ "{}" \\;
        """
    }
    else {
        """
        find -L * -type f \\
            ! -name '*.sha256' \\
            -exec sha256sum ${args} "{}" + \\
            > ${prefix}.sha256
        """
    }

    stub:
    def prefix = output_prefix ?: id
    if (as_separate_files) {
        """
        find -L * -type f \\
            ! -name '*.sha256' \\
            -exec sh -c 'touch "\$1.sha256"' _ "{}" \\;
        """
    }
    else {
        """
        touch ${prefix}.sha256
        """
    }
}

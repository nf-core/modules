// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MD5SUM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        files: List<Path>,
        as_separate_files: Boolean,
        md5sum_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        checksum: files("*.md5"),
    )

    script:
    def args = md5sum_args ?: ''
    def prefix = output_prefix ?: id
    // will only use when as_separate_files = false
    if (as_separate_files) {
        """
        find -L * -maxdepth 0 -type f \\
            ! -name '*.md5' \\
            -exec sh -c 'md5sum ${args} "\$1" > "\$1.md5"' _ "{}" \\;
        """
    }
    else {
        """
        find -L * -type f \\
            ! -name '*.md5' \\
            -exec md5sum ${args} "{}" + \\
            > ${prefix}.md5
        """
    }

    stub:
    def prefix = output_prefix ?: id
    if (as_separate_files) {
        """
        find -L * -type f \\
            ! -name '*.md5' \\
            -exec sh -c 'touch "\$1.md5"' _ "{}" \\;
        """
    }
    else {
        """
        touch ${prefix}.md5
        """
    }
}

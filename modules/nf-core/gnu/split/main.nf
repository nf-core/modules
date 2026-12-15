// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GNU_SPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        gnu_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split: files("${prefix}.*"),
    )

    script:
    def args = gnu_split_args ?: ''
    prefix = output_prefix ?: "${id}.split"
    def suffix = input.extension
    if (suffix == 'gz') {
        def next_suffix = input.baseName.contains('.') ? input.baseName.replaceFirst(/.*\./, '') : ''
        """
        gunzip -c ${input} | split ${args} --additional-suffix=.${next_suffix} - ${prefix}.
        gzip ${prefix}.*

        """
    }
    else {
        """
        split ${args} --additional-suffix=.${suffix} ${input} ${prefix}.

        """
    }

    stub:
    prefix = output_prefix ?: "${id}.split"
    """
    touch ${prefix}.000.csv ${prefix}.001.csv ${prefix}.002.csv

    """
}

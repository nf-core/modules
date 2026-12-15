// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOMER_FINDPEAKS {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tagDir: Path,
        uniqmap: Path?,
        homer_findpeaks_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.peaks.txt"),
    )

    script:
    def args = homer_findpeaks_args ?: ''
    def prefix = output_prefix ?: uniqmap ? "${id}-${uniqmap.baseName}" : id
    def uniqmap_flag = uniqmap ? "-uniqmap ${uniqmap}" : ""
    """

    findPeaks \\
        ${tagDir} \\
        ${args} \\
        -o ${prefix}.peaks.txt \\
        ${uniqmap_flag}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.peaks.txt
    """
}

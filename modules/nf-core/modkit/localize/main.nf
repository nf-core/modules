// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_LOCALIZE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bedmethyl: Path,
        tbi: Path,
        sizes: Path,
        regions: Path,
        modkit_localize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        chart: file("*.html"),
        log: file("*.log"),
    )

    script:
    def args = modkit_localize_args ?: ''
    def prefix = output_prefix ?: id
    def chart = "--chart ${prefix}.localize.html --name ${prefix}"
    """
    modkit \\
        localize \\
        ${args} \\
        --threads ${task.cpus} \\
        --genome-sizes ${sizes} \\
        --regions ${regions} \\
        ${chart} \\
        --log-filepath ${prefix}.localize.log \\
        --force \\
        -o ${prefix}.localize.tsv \\
        ${bedmethyl}
    """

    stub:
    def args = modkit_localize_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.localize.tsv
    touch ${prefix}.localize.html
    touch ${prefix}.localize.log
    """
}

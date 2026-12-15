// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPPA_EXAMINEHEATTREE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jplace: Path,
        gappa_examineheattree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        newick: file("*.newick", optional: true),
        nexus: file("*.nexus", optional: true),
        phyloxml: file("*.phyloxml", optional: true),
        svg: file("*.svg", optional: true),
        colours: file("*.colours.txt"),
        log: file("*.log"),
    )

    script:
    def args = gappa_examineheattree_args ?: ''
    def prefix = output_prefix ?: id
    """
    gappa \\
        examine \\
        heat-tree \\
        --threads ${task.cpus} \\
        --file-prefix ${prefix}. \\
        --jplace-path ${jplace} \\
        ${args} \\
        --log-file ${prefix}.log

    grep '^ *At' ${prefix}.log > ${prefix}.colours.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.colours.txt
    touch ${prefix}.log
    """
}

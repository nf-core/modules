// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CMAPLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        newick: Path?,
        cmaple_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        treefile: file("*.treefile"),
        log: file("*.log"),
    )

    script:
    def args = cmaple_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = aln.extension == "gz"
    def aln_name = is_compressed ? aln.baseName : "${aln}"
    def uncompress_input = is_compressed ? "gzip -c -d ${aln} > ${aln_name}" : ''
    def tree_arg = newick ? "-t ${newick}" : ""
    """
    ${uncompress_input}

    cmaple-aa \\
        ${args} \\
        -nt ${task.cpus} \\
        --prefix ${prefix} \\
        ${tree_arg} \\
        -aln ${aln_name}
    """

    stub:
    def args = cmaple_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.treefile
    touch ${prefix}.log
    """
}

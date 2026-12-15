// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGE_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        conversion_table: Path,
        taxonomy_tree: Path,
        name_table: Path,
        size_table: Path?,
        centrifuge_build_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cf: file(prefix, type: 'dir'),
    )

    script:
    def args = centrifuge_build_args ?: ''
    prefix = output_prefix ?: id
    def size_table_cmd = size_table ? "--size_table ${size_table}" : ""
    """
    mkdir ${prefix}

    centrifuge-build \\
        -p ${task.cpus} \\
        ${fasta} \\
        ${prefix}/${prefix} \\
        --conversion-table ${conversion_table} \\
        --taxonomy-tree ${taxonomy_tree} \\
        --name-table ${name_table} \\
        ${size_table_cmd} \\
        ${args} \\
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/
    touch ${prefix}/${prefix}.1.cf
    touch ${prefix}/${prefix}.2.cf
    touch ${prefix}/${prefix}.3.cf
    touch ${prefix}/${prefix}.4.cf
    """
}

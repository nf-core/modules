// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MISOPY_INDEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        misopy_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        miso_index: file(prefix, type: 'dir'),
    )

    script:
    def args = misopy_index_args ?: ''
    prefix = output_prefix ?: id
    """
    grep -v "^#" ${gff3} | \\
    awk 'BEGIN{OFS="\\t"} NF==9 && \$6~/^[0-9.]+\$/ || \$6=="." {print}' > filtered.gff3

    index_gff \\
        --index filtered.gff3 \\
        ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/compressed_ids_to_genes.shelve.{bak,dat,dir}
    touch ${prefix}/genes_to_filenames.shelve.{bak,dat,dir}
    touch ${prefix}/genes.gff
    """
}

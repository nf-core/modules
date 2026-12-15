// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TD2_LONGORFS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        min_len: Integer?,
        abs_min_len: Integer?,
        gene_transmap: Path?,
        td2_longorfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        orfs: files("${prefix}/longorfs/longest_orfs.{cds,pep,gff3}"),
    )

    script:
    def args = td2_longorfs_args ?: ''
    prefix = output_prefix ?: id

    def min_length = min_len ?: 90
    def absolute_min_length = abs_min_len ?: 90
    def gene_trans_map = gene_transmap ? "--gene-trans-map ${gene_transmap}" : ''

    """
    TD2.LongOrfs \\
        -t ${fasta} \\
        --min-length ${min_length} \\
        --absolute-min-length ${absolute_min_length} \\
        ${gene_trans_map} \\
        --output-dir ${prefix}/longorfs \\
        --threads ${task.cpus} \\
        --memory-threshold ${task.memory.toGiga()} \\
        --verbose \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}/longorfs
    touch ${prefix}/longorfs/longest_orfs.cds
    touch ${prefix}/longorfs/longest_orfs.gff3
    touch ${prefix}/longorfs/longest_orfs.pep
    """
}

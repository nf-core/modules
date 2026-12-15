// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXONKIT_LCA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxids: String?,
        taxidsfile: Path?,
        taxdb: Path,
        taxonkit_lca_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = taxonkit_lca_args ?: ''
    def prefix = output_prefix ?: id
    if (!taxids && !taxidsfile) {
        error("Error: Neither taxids nor taxidsfile provided! ")
    }
    if (taxids && taxidsfile) {
        error("Error: Both taxids and taxidsfile provided, and only one should be passed! ")
    }
    """
    taxonkit \\
        lca \\
        ${args} \\
        --data-dir ${taxdb} \\
        --threads ${task.cpus} \\
        --out-file ${prefix}.tsv \\
        ${taxids ? "<<< '${taxids}'" : "${taxidsfile}"}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXONKIT_NAME2TAXID {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        names_txt: Path?,
        taxdb: Path,
        name: String?,
        taxonkit_name2taxid_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = taxonkit_name2taxid_args ?: ''
    def prefix = output_prefix ?: id
    if (!((!name && names_txt) || (name && !names_txt))) {
        error("Give either name or names_txt, not both")
    }
    """
    taxonkit \\
        name2taxid \\
        ${args} \\
        --data-dir ${taxdb} \\
        --threads ${task.cpus} \\
        --out-file ${prefix}.tsv \\
        ${name ? "<<< '${name}'" : "${names_txt}"}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

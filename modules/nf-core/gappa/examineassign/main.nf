// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPPA_EXAMINEASSIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jplace: Path,
        taxonomy: Path,
        gappa_examineassign_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profile: file("*profile.tsv"),
        labelled_tree: file("*labelled_tree.newick"),
        per_query: file("*per_query.tsv", optional: true),
        krona: file("*krona.profile", optional: true),
        sativa: file("*sativa.tsv", optional: true),
    )

    script:
    def args = gappa_examineassign_args ?: ''
    def prefix = output_prefix ?: id
    // gappa reads a gzipped jplace natively, but a gzipped taxon file is read as text and
    // fails with "A line in the taxon file didn't have two tab separated columns".
    def taxonfile = taxonomy.name.endsWith('.gz') ? taxonomy.baseName : "${taxonomy}"
    def gunzip = taxonomy.name.endsWith('.gz') ? "gzip -cd ${taxonomy} > ${taxonfile}" : ""
    """
    ${gunzip}

    gappa \\
        examine assign \\
        ${args} \\
        --threads ${task.cpus} \\
        --jplace-path ${jplace} \\
        --taxon-file ${taxonfile} \\
        --file-prefix ${prefix}.
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.profile.tsv
    touch ${prefix}.labelled_tree.newick
    """
}

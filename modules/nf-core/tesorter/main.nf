// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TESORTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db_hmm: Path?,
        tesorter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        domtbl: file("*.domtbl"),
        dom_faa: file("*.dom.faa"),
        dom_tsv: file("*.dom.tsv"),
        dom_gff3: file("*.dom.gff3"),
        cls_tsv: file("*.cls.tsv", optional: true),
        cls_lib: file("*.cls.lib", optional: true),
        cls_pep: file("*.cls.pep", optional: true),
    )

    script:
    def args = tesorter_args ?: ''
    def prefix = output_prefix ?: id
    def db_hmm_arg = db_hmm ? "--db-hmm ${db_hmm}" : ''
    """
    TEsorter \\
        ${db_hmm_arg} \\
        --processors ${task.cpus} \\
        -pre ${prefix} \\
        ${args} \\
        ${fasta}
    """

    stub:
    def args = tesorter_args ?: ''
    def prefix = output_prefix ?: id
    def touch_opts = (!args.contains('-genome')) ? 'Yes' : 'No'
    """
    touch ${prefix}.domtbl
    touch ${prefix}.dom.faa
    touch ${prefix}.dom.tsv
    touch ${prefix}.dom.gff3

    if [ "${touch_opts}" = "Yes" ]; then
        touch ${prefix}.cls.tsv
        touch ${prefix}.cls.lib
        touch ${prefix}.cls.pep
    fi
    """
}

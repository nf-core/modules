// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WFMASH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta_gz: Path,
        paf: Path?,
        gzi: Path,
        fai: Path,
        query_self: Boolean,
        fasta_query_list: Path?,
        wfmash_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        paf: file("*.paf"),
    )

    script:
    def args = wfmash_args ?: ''
    def prefix = output_prefix ? output_prefix : paf ? id + "." + (paf.baseName ? paf.baseName.tokenize(".")[-1] : "") : id
    def query_list = fasta_query_list ? "--query-file-list ${fasta_query_list}" : ""
    def query = query_self ? "${fasta_gz}" : ""
    def paf_mappings = paf ? "--input-paf ${paf}" : ""
    """
    wfmash \\
        ${fasta_gz} \\
        ${query} \\
        ${query_list} \\
        --threads ${task.cpus} \\
        ${paf_mappings} \\
        ${args} > ${prefix}.paf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.paf
    """
}

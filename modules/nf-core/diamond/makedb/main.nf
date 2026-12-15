// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_MAKEDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        taxonmap: Path?,
        taxonnodes: Path?,
        taxonnames: Path?,
        diamond_makedb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file("*.dmnd"),
    )

    script:
    def args = diamond_makedb_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def insert_taxonmap = taxonmap ? "--taxonmap ${taxonmap}" : ""
    def insert_taxonnodes = taxonnodes ? "--taxonnodes ${taxonnodes}" : ""
    def insert_taxonnames = taxonnames ? "--taxonnames ${taxonnames}" : ""

    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    diamond \\
        makedb \\
        --threads ${task.cpus} \\
        --in  ${fasta_name} \\
        -d ${prefix} \\
        ${args} \\
        ${insert_taxonmap} \\
        ${insert_taxonnodes} \\
        ${insert_taxonnames}
    """

    stub:
    def args = diamond_makedb_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo "${args}"
    touch ${prefix}.dmnd
    """
}

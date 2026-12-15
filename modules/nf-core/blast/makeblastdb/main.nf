// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_MAKEBLASTDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        taxid_map: Path?,
        blast_makeblastdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = blast_makeblastdb_args ?: ''
    prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def taxid_map_cmd = taxid_map ? "-taxid_map ${taxid_map}" : ""
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    makeblastdb \\
        -in ${fasta_name} \\
        -out ${prefix}/${fasta_name} \\
        ${args} \\
        ${taxid_map_cmd}

    """

    stub:
    prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    """
    touch ${fasta_name}.fasta
    touch ${fasta_name}.fasta.ndb
    touch ${fasta_name}.fasta.nhr
    touch ${fasta_name}.fasta.nin
    touch ${fasta_name}.fasta.njs
    touch ${fasta_name}.fasta.not
    touch ${fasta_name}.fasta.nsq
    touch ${fasta_name}.fasta.ntf
    touch ${fasta_name}.fasta.nto
    mkdir ${prefix}
    mv ${fasta_name}* ${prefix}

    """
}

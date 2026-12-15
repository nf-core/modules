// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_BLASTN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        taxidlist: Path?,
        taxids: String?,
        negative_tax: Boolean?,
        blast_blastn_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file('*.txt'),
    )

    script:
    def args = blast_blastn_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def negative_tax_cmd = negative_tax ? "negative_" : ""
    def taxidlist_cmd = taxidlist ? "-${negative_tax_cmd}taxidlist ${taxidlist}" : ""
    def taxids_cmd = taxids ? "-${negative_tax_cmd}taxids ${taxids}" : ""
    if (taxidlist_cmd && taxids_cmd) {
        log.error("ERROR: taxidlist and taxids can not be used at the same time, choose only one argument to use for tax id filtering.")
    }

    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    export BLASTDB=${db}

    DB=`find -L ./ -name "*.nal" | sed 's/\\.nal\$//'`
    if [ -z "\$DB" ]; then
        DB=`find -L ./ -name "*.nin" | sed 's/\\.nin\$//'`
    fi
    echo Using \$DB

    blastn \\
        -num_threads ${task.cpus} \\
        -db \$DB \\
        -query ${fasta_name} \\
        ${taxidlist_cmd} \\
        ${taxids_cmd} \\
        ${args} \\
        -out ${prefix}.txt

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt

    """
}

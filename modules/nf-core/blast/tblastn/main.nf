// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_TBLASTN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        blast_tblastn_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file('*.txt'),
    )

    script:
    def args = blast_tblastn_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    DB=`find -L ./ -name "*.nal" | sed 's/\\.nal\$//'`
    if [ -z "\$DB" ]; then
        DB=`find -L ./ -name "*.nin" | sed 's/\\.nin\$//'`
    fi
    echo Using \$DB

    tblastn \\
        -num_threads ${task.cpus} \\
        -db \$DB \\
        -query ${fasta_name} \\
        ${args} \\
        -out ${prefix}.txt

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt

    """
}

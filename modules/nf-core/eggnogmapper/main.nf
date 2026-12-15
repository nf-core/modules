// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EGGNOGMAPPER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path?,
        eggnog_data_dir: Path,
        search_mode: String,
        eggnogmapper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        annotations: file("*.emapper.annotations"),
        orthologs: file("*.emapper.seed_orthologs", optional: true),
        hits: file("*.emapper.hits", optional: true),
    )

    script:
    def args = eggnogmapper_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.extension == '.gz'
    def fasta_name = is_compressed ? fasta.baseName : "${fasta}"
    def db_flags = ['diamond': '--dmnd_db', 'novel_fams': '--dmnd_db', 'mmseqs': '--mmseqs_db', 'hmmer': '--database', 'no_search': '--annotate_hits_table', 'cache': '--cache']
    def db_path = (db && db.isDirectory()) ? "${db}/${db.name}" : "${db}"
    def db_arg = db && db_flags[search_mode] ? "${db_flags[search_mode]} ${db_path}" : ''
    def dbmem = task.memory.toMega() > 40000 ? '--dbmem' : ''
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    emapper.py \\
        ${args} \\
        --cpu ${task.cpus} \\
        -i ${fasta_name} \\
        --data_dir ${eggnog_data_dir} \\
        -m ${search_mode} \\
        ${db_arg} \\
        ${dbmem} \\
        --output ${prefix}
    """

    stub:
    def args = eggnogmapper_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.emapper.annotations
    touch ${prefix}.emapper.seed_orthologs
    touch ${prefix}.emapper.hits
    """
}

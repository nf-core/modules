// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPCOMBI2_PARSETABLES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        amp_input: List<Path>,
        faa_input: Path,
        gbk_input: Path,
        opt_amp_db_dir: Path?,
        opt_interproscan: Path?,
        opt_amp_db: String,
        ampcombi2_parsetables_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sample_dir: file(prefix, type: 'dir'),
        tsv: file("${prefix}/${prefix}_ampcombi.tsv", optional: true),
        full_log: file("Ampcombi_parse_tables.log", optional: true),
        db: file("amp_${opt_amp_db}_database", type: 'dir', optional: true),
    )

    script:
    def args = ampcombi2_parsetables_args ?: ''
    prefix = output_prefix ?: id
    def db_dir = opt_amp_db_dir ? "--amp_database_dir ${opt_amp_db_dir}" : ""
    def interpro = opt_interproscan ? "--interproscan_output ${opt_interproscan}" : ""

    """
    ampcombi parse_tables \\
        --path_list '${amp_input.collect { file_path -> "${file_path}" }.join("' '")}' \\
        --faa ${faa_input} \\
        --gbk ${gbk_input} \\
        --sample_list ${prefix} \\
        --amp_database ${opt_amp_db} \\
        ${db_dir} \\
        ${interpro} \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${id}_mmseqs_matches.tsv
    touch ${prefix}/${id}_ampcombi.tsv
    touch ${prefix}/${id}_amp.faa
    touch ${prefix}/${id}_ampcombi.log
    touch Ampcombi_parse_tables.log

    mkdir -p amp_${opt_amp_db}_database
    mkdir -p amp_${opt_amp_db}_database/mmseqs2
    touch amp_${opt_amp_db}_database/*.fasta
    touch amp_${opt_amp_db}_database/*.txt
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB.dbtype
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB_h
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB_h.dbtype
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB_h.index
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB.index
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB.lookup
    touch amp_${opt_amp_db}_database/mmseqs2/ref_DB.source
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMRFINDERPLUS_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        organism: String?,
        is_proteins: Boolean,
        amrfinderplus_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.tsv"),
        mutation_report: file("${prefix}-mutations.tsv", optional: true),
        tool_version: env('VER'),
        db_version: env('DBVER'),
    )

    script:
    def args = amrfinderplus_run_args ?: ''
    prefix = output_prefix ?: id
    def is_compressed_fasta = fasta.name.endsWith(".gz") ? true : false
    def is_compressed_db = db.name.endsWith(".gz") ? true : false

    def organism_param = organism ? "--organism ${organism} --mutation_all ${prefix}-mutations.tsv" : ""
    def fasta_name = fasta.name.replace(".gz", "")
    def fasta_param = is_proteins ? "-p" : "-n"
    """
    if [ "${is_compressed_fasta}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    if [ "${is_compressed_db}" == "true" ]; then
        mkdir amrfinderdb
        tar xzvf ${db} -C amrfinderdb
    else
        mv ${db} amrfinderdb
    fi

    amrfinder \\
        ${fasta_param} ${fasta_name} \\
        ${organism_param} \\
        ${args} \\
        --database amrfinderdb \\
        --threads ${task.cpus} > ${prefix}.tsv

    VER=\$(amrfinder --version)
    DBVER=\$(amrfinder --database amrfinderdb --database_version 2>&1 | grep -oE '[0-9]{4}-[0-9]{2}-[0-9]{2}\\.[0-9]+' | tail -1)
    """

    stub:
    def args = amrfinderplus_run_args ?: ''
    prefix = output_prefix ?: id
    // WARN: DB version information will not be provided for the database in the stub run, since it is not actually downloaded through the update module
    """
    echo ${args}

    touch ${prefix}.tsv
    ${organism ? "touch ${prefix}-mutations.tsv" : ""}

    VER=\$(amrfinder --version)
    DBVER="2026-01-01.1"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARIBA_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        db: Path,
        ariba_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}/*"),
    )

    script:
    def args = ariba_run_args ?: ''
    prefix = output_prefix ?: id
    def db_name = db.name.replace('.tar.gz', '')
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    tar -xzvf ${db}
    ariba \\
        run \\
        ${db_name}/ \\
        ${reads.join(' ')} \\
        ${prefix} \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p ${prefix}
    touch ${prefix}/report.tsv
    touch ${prefix}/debug.report.tsv
    echo '' | gzip > ${prefix}/assembled_genes.fa.gz
    echo '' | gzip > ${prefix}/assembled_seqs.fa.gz
    echo '' | gzip > ${prefix}/assemblies.fa.gz
    touch ${prefix}/version_info.txt
    """
}

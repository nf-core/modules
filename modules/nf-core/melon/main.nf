// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MELON {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        database: Path,
        k2_db: Path?,
        melon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv_output: files("${prefix}/*.tsv"),
        json_output: files("${prefix}/*.json"),
        log: file("${prefix}.log"),
    )

    script:
    def args = melon_args ?: ''
    prefix = output_prefix ?: id
    def k2_db_arg = k2_db ? "--db-kraken ${k2_db}" : ''
    """
    melon \\
        ${reads.join(' ')} \\
        --db ${database} \\
        --output ${prefix} \\
        --threads ${task.cpus} \\
        ${k2_db_arg} \\
        ${args} \\
        2>| >(tee ${prefix}.log >&2)
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.tsv
    touch ${prefix}/${prefix}.json
    touch ${prefix}.log
    """
}

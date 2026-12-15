// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DUCKDB_TABLE2PARQUET {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        table: Path,
        duckdb_table2parquet_args: String?,
        duckdb_table2parquet_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        parquet: file("*.parquet"),
    )

    script:
    def args = duckdb_table2parquet_args ? ", ${duckdb_table2parquet_args}" : '' // read_csv options
    def args2 = duckdb_table2parquet_args2 ? ", ${duckdb_table2parquet_args2}" : '' // Copy options
    def prefix = output_prefix ?: id
    def stem = table.name.replaceAll(/\.(gz|zst)$/, '')
    def delim = stem.endsWith('.tsv') ? '\\t' : stem.endsWith('.csv') ? ',' : null
    if (!delim) {
        error("DUCKDB_TABLE2PARQUET: cannot determine a delimiter for '${table.name}' -- expected a .csv or .tsv suffix, optionally followed by .gz or .zst")
    }
    // SQL string literals escape an embedded "'" by doubling it, not with a backslash.
    def sqlLit = { s -> "${s}".replace("'", "''") }
    def tableSql = sqlLit.call(table)
    def prefixSql = sqlLit.call(prefix)
    def sql = """\
        SET threads=${task.cpus};
        SET memory_limit='${task.memory.toGiga()}GB';
        SET temp_directory='.';
        COPY (SELECT * FROM read_csv('${tableSql}', delim='${delim}', header=true${args})) TO '${prefixSql}.parquet' (FORMAT PARQUET${args2});
"""
    // Quoted heredoc: no shell expansion in the body. The delimiter is the body's own hash, so no
    // value in the body can contain it, and it is the same on every run, which keeps -resume working.
    def heredocTag = "SQL_${sql.md5()}"
    """
    duckdb <<'${heredocTag}'
${sql}${heredocTag}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.parquet
    """
}

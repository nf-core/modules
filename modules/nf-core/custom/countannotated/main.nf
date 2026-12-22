// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

def sqlString(v) {
    return "'" + v.toString().replace("'", "''") + "'"
}

def sqlName(v) {
    return '"' + v.toString().replace('"', '""') + '"'
}

// quote and escape are off because annotation texts can hold unpaired quote characters.
// skip=0 stops DuckDB from silently passing over a header with fewer fields than the rows.
def readTsv(table) {
    return "read_csv(${sqlString(table)}, delim='\\t', header=true, all_varchar=true, quote='', escape='', comment='', skip=0)"
}

process CUSTOM_COUNTANNOTATED {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2d/2d154f672759b4364a32c3fac89dc1a924cd1c31b5da3baa554de76db2ff10ff/data'
        : 'community.wave.seqera.io/library/duckdb-cli_gzip_sed:89780b62b138fc0d'}"

    input:
    tuple val(meta), path(counts), val(names), val(filters), path(annotations, stageAs: 'annotations/?/*')

    output:
    tuple val(meta), path("${prefix}.tsv.gz"), emit: tsv
    tuple val("${task.process}"), val('duckdb'), eval("duckdb --version | sed 's/^v//; s/ .*//'"), topic: versions, emit: versions_duckdb

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.annotated_counts"
    def columns = [names].flatten()
    def tables  = [annotations].flatten()
    def wheres  = [filters ?: tables.collect { '' }].flatten()
    if ( !tables || columns.size() != tables.size() || wheres.size() != tables.size() ) {
        error("CUSTOM_COUNTANNOTATED: ${columns.size()} names and ${wheres.size()} filters for ${tables.size()} annotation tables")
    }
    def reserved = (['sample'] + columns)*.toString()*.toLowerCase()
    if ( reserved.unique(false).size() != reserved.size() ) {
        error("CUSTOM_COUNTANNOTATED: the names must be unique and not 'sample': ${columns.join(', ')}")
    }
    // DuckDB reads an empty field as NULL, which sum() skips; as '' the cast fails, as it does for NA.
    // Counts have at most two decimals; a long sum of doubles drifts after the tenth digit.
    def sums = columns.withIndex().collect { name, i ->
        ", format('{:.15g}', round(sum(CASE WHEN a.in${i} THEN CAST(coalesce(c.count, '') AS DOUBLE) ELSE 0 END), 2)) AS ${sqlName(name)}"
    }
    def flags = tables.withIndex().collect { _table, i -> ", bool_or(i = ${i}) AS in${i}" }
    def orfs  = tables.withIndex().collect { table, i -> "SELECT orf, ${i} AS i FROM ${readTsv(table)}${wheres[i] ? " WHERE ${wheres[i]}" : ''}" }
    // The annotations are combined to one row per ORF before the join: an ORF with several hits
    // is counted once, and one join needs much less memory than one per table.
    // They must stay in a WITH clause: in a subquery of the join, DuckDB takes a column that is
    // missing from an annotation table from the counts table instead, without an error.
    def sql = """\
        SET threads=${task.cpus};
        ${task.memory ? "SET memory_limit='${(task.memory.toMega() * 0.8) as long}MB';" : ''}
        SET temp_directory='.';
        SET preserve_insertion_order=false;
        COPY (
            WITH annotated AS (
                SELECT orf
                    ${flags.join('\n                    ')}
                FROM (
                    ${orfs.join('\n                    UNION ALL ')}
                )
                GROUP BY orf
            )
            SELECT c.sample
                ${sums.join('\n                ')}
            FROM ${readTsv(counts)} c
            LEFT JOIN annotated a ON c.orf = a.orf
            GROUP BY c.sample
            ORDER BY c.sample
        ) TO ${sqlString("${prefix}.tsv.gz")} (FORMAT csv, DELIMITER '\\t', HEADER);
"""
    // Quoted heredoc: no shell expansion in the body. The delimiter is the body's own hash, so no
    // value in the body can contain it, and it is the same on every run, which keeps -resume working.
    def heredocTag = "SQL_${sql.md5()}"
    // DuckDB reads some truncated gzip files without an error, hence gzip -t
    """
    shopt -s dotglob nullglob
    for table in ./*.gz annotations/*/*.gz; do
        gzip -tf "\$table"
    done

    duckdb <<'${heredocTag}'
${sql}${heredocTag}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.annotated_counts"
    """
    echo "" | gzip > "${prefix}.tsv.gz"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CUSTOM_TABULARTOGSEARNK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c1/c1819ccdfcaef475099e8c9c789698ba515311326887600c7465e375a00463fd/data'
        : 'community.wave.seqera.io/library/gawk:5.1.0--e2a485f195d5814e'}"

    input:
    tuple val(meta), path(tabular)

    output:
    tuple val(meta), path("*.rnk"), emit: rnk
    tuple val("${task.process}"), val('gawk'), eval("gawk --version 2>&1 | sed '1!d;s/^.*GNU Awk //; s/, .*//'"), emit: versions_gawk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: [:]
    def prefix = task.ext.prefix ?: "${meta.id}"
    def id_column = args.id_column ?: 1
    def score_column = args.score_column ?: 2
    def separator = args.separator ? "${args.separator}" : (tabular.getName().endsWith(".csv") ? ',' : '\t')
    separator = separator == '\t' ? '\\t' : separator

    """
    gawk -F'${separator}' -v OFS='\\t' -v id_col='${id_column}' -v score_col='${score_column}' '
        function unquote(x) { gsub(/^"|"\$/, "", x); return x }
        { sub(/\\r\$/, "") }
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                name = unquote(\$i)
                if (name == id_col) id_idx = i
                if (name == score_col) score_idx = i
            }
            if (!id_idx && id_col ~ /^[0-9]+\$/) id_idx = id_col + 0
            if (!score_idx && score_col ~ /^[0-9]+\$/) score_idx = score_col + 0
            if (!id_idx || !score_idx) {
                print "Could not find id column (" id_col ") or score column (" score_col ") in header of " FILENAME > "/dev/stderr"
                exit 1
            }
            next
        }
        {
            id = unquote(\$id_idx)
            score = unquote(\$score_idx)
            if (id != "" && tolower(score) !~ /^(|na|nan|[+-]?inf(inity)?)\$/) print id, score
        }
    ' ${tabular} > ${prefix}.rnk
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rnk
    """
}

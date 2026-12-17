// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CUSTOM_TABULARTOGSEARNK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d8/d809369ef0dfb6f580ebb812d33e442db2866d73757acc6a490ad9aa1a55ef10/data'
        : 'community.wave.seqera.io/library/coreutils:9.5--e94c8172b8bba3cf'}"

    input:
    tuple val(meta), path(tabular)

    output:
    tuple val(meta), path("*.rnk"), emit: rnk
    tuple val("${task.process}"), val('mawk'), eval("mawk --version | sed '1!d;s/mawk //;s/ .*//'"), emit: versions_mawk, topic: versions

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
    mawk -F'${separator}' -v OFS='\\t' -v id_col='${id_column}' -v score_col='${score_column}' '
        function unquote(x) { gsub(/^"|"\$/, "", x); return x }
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                name = unquote(\$i)
                if (name == id_col) id_idx = i
                if (name == score_col) score_idx = i
            }
            if (!id_idx && id_col ~ /^[0-9]+\$/) id_idx = id_col + 0
            if (!score_idx && score_col ~ /^[0-9]+\$/) score_idx = score_col + 0
            if (!id_idx || !score_idx) {
                print "Could not find id column (" id_col ") or score column (" score_col ") in header" > "/dev/stderr"
                exit 1
            }
            next
        }
        {
            id = unquote(\$id_idx)
            score = unquote(\$score_idx)
            if (id != "" && score != "" && score != "NA" && score != "NaN") print id, score
        }
    ' ${tabular} > ${prefix}.rnk
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rnk
    """
}

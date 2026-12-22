// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DRHIP {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/33/33069216401a9d2bc9a07bc01c69a0fe55794dc7791aa7e2f496f3a9b9a9fc9e/data'
        : 'community.wave.seqera.io/library/drhip:0.1.5--38b2dbd9036d8564'}"

    input:
    tuple val(meta), path(json)

    output:
    tuple val(meta), path("*_combined_summary.{csv,tab}"), emit: summary
    tuple val(meta), path("*_combined_sites.{csv,tab}"), emit: sites
    tuple val(meta), path("*_combined_comparison_summary.{csv,tab}"), emit: comparison_summary, optional: true
    tuple val(meta), path("*_combined_comparison_site.{csv,tab}"), emit: comparison_site, optional: true
    tuple val("${task.process}"), val('drhip'), eval("drhip --version | sed 's/drhip //'"), topic: versions, emit: versions_drhip

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    for file in ${json}; do
        if [[ \$file =~ ^(.+)[._](BUSTED|CONTRASTFEL|FEL|MEME|PRIME|RELAX)\\.json\$ ]]; then
            mkdir -p hyphy/\${BASH_REMATCH[2]}
            ln -s ../../\$file hyphy/\${BASH_REMATCH[2]}/\${BASH_REMATCH[1]}.\${BASH_REMATCH[2]}.json
        else
            echo "ERROR: \$file is not named <gene>_<METHOD>.json or <gene>.<METHOD>.json with a METHOD read by DRHIP" >&2
            exit 1
        fi
    done

    # DRHIP orders columns by Python string hash
    export PYTHONHASHSEED=0

    drhip \\
        --input hyphy \\
        --output drhip \\
        ${args} > drhip.log
    cat drhip.log

    # DRHIP exits 0 when a gene fails, printing this message instead
    if grep -q '^Generated an exception' drhip.log; then
        echo "ERROR: DRHIP failed on at least one gene, see the log above" >&2
        exit 1
    fi

    for file in drhip/combined_*; do
        mv \$file ${prefix}_\${file#drhip/}
    done
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def extension = args.contains('--tabular') ? 'tab' : 'csv'
    """
    echo ${args}

    touch ${prefix}_combined_summary.${extension}
    touch ${prefix}_combined_sites.${extension}
    """
}

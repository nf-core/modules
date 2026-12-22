// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KNOTANNOTSV {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9a/9a19e565b59bc7ed7c3ed0a305042170740bebda4737a14166bca1a993b94bb1/data'
        : 'community.wave.seqera.io/library/knotannotsv:1.1.5--42820f405cbd42fe'}"

    input:
    tuple val(meta), path(annotsv_tsv), val(knot_out_xl)

    output:
    tuple val(meta), path("*.{html,xlsm}"), emit: output_file
    // CHANGE bellow when UPDATE
    tuple val("${task.process}"), val('knotannotsv'), val('1.1.5'), emit: versions_knotannotsv, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def knot_script = knot_out_xl ? 'knotAnnotSV2XL.pl' : 'knotAnnotSV.pl'
    def config_file = "\${CONDA_PREFIX:-/usr/local}/share/knotAnnotSV/config_AnnotSV.yaml"
    """
    # This tool always name outFile based on inFile (eg: sample.tsv -> sample.html)
    # So rename inFile on-the-fly to re-enable control of outName by 'ext.prefix'
    mv ${annotsv_tsv} ${prefix}.tsv

    ${knot_script} \\
        ${args} \\
        --configFile ${config_file} \\
        --annotSVfile ${prefix}.tsv
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def out_file = knot_out_xl ? "${prefix}.xlsm" : "${prefix}.html"
    """
    echo ${args}

    touch ${out_file}
    """
}

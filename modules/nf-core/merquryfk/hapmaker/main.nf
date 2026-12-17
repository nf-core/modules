// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MERQURYFK_HAPMAKER {
    tag "${meta.id}"
    label 'process_low'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/56641ad3d1130e668134edc752fdf0bed1cc31da3b3d74730aa6edf40527493a/data'
        : 'community.wave.seqera.io/library/merquryfk:1.2--f21b6c1cbbbbfe64'}"

    input:
    tuple val(meta), path(matktab, stageAs: "mat/*")
    tuple val(meta2), path(patktab, stageAs: "pat/*")
    tuple val(meta3), path(childktab, stageAs: "child/*")

    output:
    tuple val(meta), path("*mat.ktab*", hidden: true), emit: mat_hap_ktab
    tuple val(meta2), path("*pat.ktab*", hidden: true), emit: pat_hap_ktab
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('merquryfk'), val('1.2'), emit: versions_merquryfk, topic: versions
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('fastk'), val('1.2'), emit: versions_fastk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    if ([matktab, patktab, childktab].any { ktabs -> !ktabs }) {
        error("merquryfk/hapmaker: Missing required input ktab files for mat, pat, or child.")
    }
    def input_mat = matktab.find { path -> path.name.endsWith(".ktab") }.fileName.name - ~/\.ktab/
    def input_pat = patktab.find { path -> path.name.endsWith(".ktab") }.fileName.name - ~/\.ktab/
    def input_child = childktab.find { path -> path.name.endsWith(".ktab") }.fileName.name - ~/\.ktab/
    """
    HAPmaker \\
        ${args} \\
        -T${task.cpus} \\
        mat/${input_mat} \\
        pat/${input_pat} \\
        child/${input_child}

    Fastmv mat/${input_mat}.hap.ktab ${input_mat}.mat.ktab
    Fastmv pat/${input_pat}.hap.ktab ${input_pat}.pat.ktab
    """

    stub:
    def args = task.ext.args ?: ''
    def input_mat = matktab.find { path -> path.name.endsWith(".ktab") }.fileName.name - ~/\.ktab/
    def input_pat = patktab.find { path -> path.name.endsWith(".ktab") }.fileName.name - ~/\.ktab/
    """
    echo ${args}
    touch ${input_mat}.mat.ktab
    touch .${input_mat}.mat.ktab.1
    touch ${input_pat}.pat.ktab
    touch .${input_pat}.pat.ktab.1
    """
}

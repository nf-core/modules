// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MSISENSOR_SCAN {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cd/cdb01e2ca96d56709f58aa684364399ec064e25a08035a0353b5022fb1f391ba/data'
        : 'community.wave.seqera.io/library/msisensor:0.5--06733979434a1a68'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.tab"), emit: txt
    tuple val("${task.process}"), val('msisensor'), eval("msisensor 2>&1 | sed -nE 's/Version:\\sv([0-9]\\.[0-9])/\\1/ p'"), emit: versions_msisensor, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
        WARNING: This module has been deprecated. Please use nf-core/modules/msisensorpro/scan

        Reason:
        This module is no longer fit for purpose as it is now archived and no longer maintained.
    """
    assert false: deprecation_message

    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    msisensor \\
        scan \\
        -d $fasta \\
        -o ${prefix}.msisensor_scan.tab \\
        $args

    """
}

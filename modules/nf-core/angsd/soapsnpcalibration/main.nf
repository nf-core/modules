// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ANGSD_SOAPSNPCALIBRATION {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a0/a0185040abdace3529e7c8ae31a80bd86a47577e0d2078b2223dc1b1c362e656/data'
        : 'community.wave.seqera.io/library/angsd_htslib:714d1c4bd0020e05'}"

    input:
    tuple val(meta), path(bams), path(bam_indices)
    tuple path(reference_fasta), path(reference_fai, stageAs: 'index/*')

    output:
    tuple val(meta), path("*_calibration_matrix"), emit: soapsnp_calibration
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | sed '1!d;s/.*version: //;s/ .*//'"), emit: versions_angsd, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args ?: ''

    // ANGSD needs the fai index to be newer than the fasta. It is copied, as touching the input breaks -resume
    def copy_ref_fai = reference_fai ? "sleep 1 && cp ${reference_fai} ." : ''

    // Note: -GL 3 and -minQ 0 hardcoded as required to perform SOAPsnp calibration
    """
    ${copy_ref_fai}
    printf '%s\\n' ${bams} > bamlist.txt

    angsd \\
        -nThreads ${task.cpus} \\
        -bam bamlist.txt \\
        -minQ 0 \\
        -GL 3 \\
        -ref ${reference_fasta} \\
        -out ${prefix} \\
        ${args} \\
        -tmpdir ${prefix}_calibration_matrix
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}_calibration_matrix
    touch ${prefix}_calibration_matrix/0.counts0
    touch ${prefix}_calibration_matrix/0.qual0
    touch ${prefix}_calibration_matrix/1.counts1
    touch ${prefix}_calibration_matrix/1.qual1
    touch ${prefix}_calibration_matrix/2.counts2
    touch ${prefix}_calibration_matrix/2.qual2
    touch ${prefix}_calibration_matrix/3.counts3
    touch ${prefix}_calibration_matrix/3.qual3
    """
}

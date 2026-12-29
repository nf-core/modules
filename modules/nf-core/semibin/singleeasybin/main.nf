// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEMIBIN_SINGLEEASYBIN {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? (task.accelerator
            ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5f/5fb1b787bbd0e8d7f39f4a1dd62be786e120a071633001189cf260c5902bdac9/data'
            : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e6/e6b21b29bcaf9f394b1dd77793d405c1a125a08fadb5269a33c9f716d717bd3f/data')
        : (task.accelerator
            ? 'community.wave.seqera.io/library/semibin_gzip_pytorch-gpu_cuda-version:5abfc8b2632c84c8'
            : 'community.wave.seqera.io/library/semibin_gzip:3b891521134186f8')}"

    input:
    tuple val(meta), path(fasta), path(bam)

    output:
    tuple val(meta), path("${prefix}/*.csv"), emit: csv
    tuple val(meta), path("${prefix}/*.h5"), emit: model, optional: true
    tuple val(meta), path("${prefix}/*.tsv"), emit: tsv
    tuple val(meta), path("${prefix}/output_bins/*.fa.gz"), emit: output_fasta, optional: true
    tuple val(meta), path("${prefix}/SemiBinRun.log"), emit: log
    tuple val("${task.process}"), val('SemiBin'), eval("SemiBin2 --version"), emit: versions_semibin, topic: versions
    tuple val("${task.process}"), val('cuda'), eval('python -c "import torch; print(torch.version.cuda or \'no CUDA available\')"'), emit: versions_cuda, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ""
    prefix = task.ext.prefix ?: "${meta.id}"
    def engine = task.accelerator ? 'gpu' : 'cpu'
    """

    SemiBin2 \\
        ${args} \\
        single_easy_bin \\
        --input-fasta ${fasta} \\
        --input-bam ${bam} \\
        --output ${prefix} \\
        -t ${task.cpus} \\
        --engine ${engine} \\
        ${args2}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/{contig_bins,recluster_bins_info}.tsv
    touch ${prefix}/{data,data_split}.csv
    touch ${prefix}/SemiBinRun.log
    mkdir ${prefix}/output_bins
    touch ${prefix}/output_bins/SemiBin_{0,1,2,3}.fa
    gzip  ${prefix}/output_bins/SemiBin*
    """
}

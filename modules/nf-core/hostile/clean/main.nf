// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HOSTILE_CLEAN {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7c/7caca3a47606de8e3460b35823193a471272aa6ab7cfafbf9aabf4615c9fa181/data'
        : 'community.wave.seqera.io/library/hostile:2.0.2--a7f5e5d341b6b94b'}"

    input:
    tuple val(meta)          , path(reads, stageAs: "input_reads/")
    tuple val(reference_name), path(reference_dir)

    output:
    tuple val(meta), path('*.fastq.gz'), emit: fastq
    tuple val(meta), path('*.json')    , emit: json
    tuple val("${task.process}"), val('hostile'), eval("hostile --version"), emit: versions_hostile, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    // Link the reads under the prefix, so that output names and the sample name in the report do not depend on input file names
    def suffix       = sorted_reads[0].name.endsWith('.gz') ? 'fastq.gz' : 'fastq'
    def reads_cmd    = meta.single_end
        ? "--fastq1 r1/${prefix}.${suffix}"
        : "--fastq1 r1/${prefix}.${suffix} --fastq2 r2/${prefix}.${suffix}"
    def link_r2      = meta.single_end ? '' : "mkdir r2 && ln -s ../${sorted_reads[1]} r2/${prefix}.${suffix}"
    """
    mkdir r1 && ln -s ../${sorted_reads[0]} r1/${prefix}.${suffix}
    ${link_r2}

    ## A directory is used as the Hostile cache; a single index file (e.g. a minimap2 .mmi) is passed by path in reference_name
    if [ -d ${reference_dir} ]; then
        export HOSTILE_CACHE_DIR=${reference_dir}
    else
        export HOSTILE_CACHE_DIR=\$PWD/hostile_cache
    fi

    ## Reorder the reads for reproducibility
    ## Set offline as we never want this process to auto-download reference files as required input channel
    hostile \\
        clean \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reads_cmd} \\
        --index ${reference_name} \\
        --output . \\
        --reorder \\
        --airplane \\
        | tee > ${prefix}.json
    """

    stub:
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def fake_reads   = meta.single_end
        ? "echo '' | gzip > ${prefix}.clean.fastq.gz"
        : "echo '' | gzip > ${prefix}.clean_1.fastq.gz\n    echo '' | gzip > ${prefix}.clean_2.fastq.gz"
    """
    export HOSTILE_CACHE_DIR=${reference_dir}
    ${fake_reads}

    touch ${prefix}.json
    """
}

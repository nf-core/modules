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
    def prefixed     = sorted_reads.withIndex().collect { read, i -> "prefixed_${i + 1}/${prefix}.${read.name.endsWith('.gz') ? 'fastq.gz' : 'fastq'}" }
    def link_cmd     = [sorted_reads, prefixed].transpose().collect { read, link -> "mkdir -p ${link.tokenize('/')[0]} && ln -s ../${read} ${link}" }.join('\n    ')
    def reads_cmd    = prefixed.withIndex().collect { link, i -> "--fastq${i + 1} ${link}" }.join(' ')
    """
    ${link_cmd}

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

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MGIKIT_DEMULTIPLEX {
    tag "$run_id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mgikit:2.1.1--h3ab6199_0' :
        'quay.io/biocontainers/mgikit:2.1.1--h3ab6199_0' }"

    input:
    tuple val(meta), path(samplesheet), path(run_dir)

    output:
    tuple val(meta), path("${prefix}/*.fastq.gz")                                                    , emit: fastq
    tuple val(meta), path("${prefix}_undetermined/*.fastq.gz")                                       , optional:true, emit: undetermined
    tuple val(meta), path("${prefix}_ambiguous/*.fastq.gz")                                          , optional:true, emit: ambiguous
    tuple val(meta), path("${prefix}/*mgikit.undetermined_barcode*")                                 , emit: undetermined_reports, optional:true
    tuple val(meta), path("${prefix}/*mgikit.ambiguous_barcode*")                                    , emit: ambiguous_reports, optional:true
    tuple val(meta), path("${prefix}/*mgikit.general")                                               , emit: general_info_reports
    tuple val(meta), path("${prefix}/*mgikit.info")                                                  , emit: index_reports
    tuple val(meta), path("${prefix}/*mgikit.sample_stats")                                          , emit: sample_stat_reports
    tuple val(meta), path("${prefix}/*mgikit.{info,general,ambiguous_barcode,undetermined_barcode}") , emit: qc_reports
    tuple val("${task.process}"), val('mgikit'), eval('mgikit --version | sed -n "s/.*kit. //p"'), emit: versions_mgikit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    run_id = meta.get('lane') ? "${meta.id}-${meta.get('lane')}" : "${meta.id}"
    prefix = task.ext.prefix ?: "out-${run_id}"

    """
    mgikit demultiplex \\
        -i "${run_dir}" \\
        -s "${samplesheet}" \\
        -o "${prefix}" \\
        ${args}

    if find ${prefix} -name 'Undetermined*.fastq.gz' -print -quit | grep -q .; then
        mkdir -p "${prefix}_undetermined"
        mv ${prefix}/Undetermined*.fastq.gz ${prefix}_undetermined/
    fi

    if find ${prefix} -name 'Ambiguous*.fastq.gz' -print -quit | grep -q .; then
        mkdir -p "${prefix}_ambiguous"
        mv ${prefix}/Ambiguous*.fastq.gz ${prefix}_ambiguous/
    fi

    """

    stub:
    run_id = meta.get('lane') ? "${meta.id}-${meta.get('lane')}" : "${meta.id}"
    prefix = task.ext.prefix ?: "out-${run_id}"
    """
    mkdir "${prefix}"
    mkdir -p "${prefix}_undetermined"

    touch "${prefix}/FC1.L01.mgikit.general"
    touch "${prefix}/FC1.L01.mgikit.info"
    touch "${prefix}/FC1.L01.mgikit.undetermined_barcode"
    touch "${prefix}/FC1.L01.mgikit.sample_stats"

    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-001_S1_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-001_S1_L01_R2_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-002_S2_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}/23-002_S2_L01_R2_001.fastq.gz"

    echo "@R001:0001:FC1:1:60:1:3 1:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}_undetermined/Undetermined_L01_R1_001.fastq.gz"
    echo "@R001:0001:FC1:1:60:1:3 2:N:0:GACGAATG\\nNNNNNNNN\\n+\\nDDDDDDDD" | gzip > "${prefix}_undetermined/Undetermined_L01_R2_001.fastq.gz"
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ULTRAPLEX {
    tag "$meta.id"
    label 'process_high'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ultraplex:1.2.10--py39hbcbf7aa_0' :
        'quay.io/biocontainers/ultraplex:1.2.10--py39hbcbf7aa_0' }"

    input:
    tuple val(meta), path(reads)
    path(barcode_file)

    output:
    tuple val(meta), path("*_matched.fastq.gz")    , emit: fastq
    tuple val(meta), path("*_no_match_*.fastq.gz") , emit: no_match_fastq, optional: true
    path "*.log"                                   , emit: report
    tuple val("${task.process}"), val('ultraplex'), val("1.2.10"), emit: versions_ultraplex, topic: versions
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    prefix      = task.ext.prefix ?: "${meta.id}"
    def input2 = reads.toList().size() > 1 ? "--input_2 ${reads[1]}": ""

    """
    ultraplex \\
        --inputfastq ${reads[0]} \\
        $input2 \\
        --barcodes $barcode_file \\
        --threads $task.cpus \\
        --outputprefix ${prefix} \\
        $args

    ## rename the matched files to be able to emit only the matched files
    MATCHES=\$( find . -type f -name '*.fastq.gz' ! -name '*_no_match_*.fastq.gz' )
    for MATCH in \$MATCHES; do
        mv \$MATCH \${MATCH/.fastq.gz/_matched.fastq.gz}
    done
    """

    stub:
    prefix      = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ultraplex_${prefix}_Sample1_Fwd_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample1_Rev_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample2_Fwd_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_Sample2_Rev_matched.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_no_match_Fwd.fastq.gz
    echo "" | gzip > ultraplex_${prefix}_no_match_Rev.fastq.gz

    touch ultraplex.log
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process READZOR {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4d9b4f9da80b6ed5d71969ce71f793ae940dd9260f44c0d31857b9c9c6137fb/data'
        : 'community.wave.seqera.io/library/readzor:0.8.3--d77d87086e1f735c'}"

    input:
    tuple val(meta), path(reads)
    val input_mode

    output:
    tuple val(meta), path(reads_out), emit: reads
    tuple val(meta), path("${prefix}_{1,2}.singles.fastq.gz"), emit: singles, optional: true
    tuple val(meta), path("${prefix}*.rejected.fastq.gz"), emit: rejected, optional: true
    tuple val(meta), path("${prefix}.summary.txt"), emit: summary
    tuple val(meta), path("${prefix}*_mqc.json"), emit: multiqc, optional: true
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('readzor'), eval("readzor --version 2>&1 | sed 's/Readzor version: //'"), emit: versions_readzor, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def mode = input_mode ?: 'standard'
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_prefix = task.ext.prefix ?: "${meta.id}_trimmed"
    reads_out = meta.single_end ? ["${reads_prefix}.fastq.gz"] : ["${reads_prefix}_1.fastq.gz", "${reads_prefix}_2.fastq.gz"]

    def input_options = [
        standard   : meta.single_end ? '--input-unpaired' : '--input-paired',
        interleaved: '--interleaved-out --input-interleaved',
        auto       : meta.single_end ? '--interleaved-out --input-files' : '--input-files',
    ]
    if (!input_options.containsKey(mode)) {
        error("READZOR: input_mode must be 'standard', 'interleaved' or 'auto', got '${mode}'")
    }
    if (mode == 'interleaved' && !meta.single_end) {
        error("READZOR: interleaved input must be one file per sample (meta.single_end: true)")
    }
    def inputs = reads instanceof List ? reads : [reads]
    if (inputs.any { input -> input.name in reads_out*.toString() }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }

    def staged = meta.single_end ? ["${prefix}.fastq.gz"] : ["${prefix}_1.fastq.gz", "${prefix}_2.fastq.gz"]
    def stage_inputs = [inputs, staged].transpose()
        .collect { src, dst -> "ln -s ../${src} input/${dst}" }
        .join('\n    ')
    def outputs = [
        "${prefix}_filtered.fastq.gz"            : "${reads_prefix}.fastq.gz",
        "${prefix}_interleaved_filtered.fastq.gz": "${reads_prefix}.fastq.gz",
        "${prefix}_R1_paired_filtered.fastq.gz"  : "${reads_prefix}_1.fastq.gz",
        "${prefix}_R2_paired_filtered.fastq.gz"  : "${reads_prefix}_2.fastq.gz",
    ] + [
        '_R1_unpaired_filtered.fastq.gz': '_1.singles.fastq.gz',
        '_R2_unpaired_filtered.fastq.gz': '_2.singles.fastq.gz',
        '_rejected.fastq.gz'            : '.rejected.fastq.gz',
        '_R1_rejected.fastq.gz'         : '_1.rejected.fastq.gz',
        '_R2_rejected.fastq.gz'         : '_2.rejected.fastq.gz',
    ].collectEntries { from, to -> ["${prefix}${from}", "${prefix}${to}"] } + [
        '.readzor_mqc.json'      : "${prefix}_mqc.json",
        '.readzor_table_mqc.json': "${prefix}_table_mqc.json",
        'results_summary.txt'    : "${prefix}.summary.txt",
        'Readzor_log.txt'        : "${prefix}.log",
    ]
    def move_outputs = outputs
        .collect { src, dst -> "if [ -f ${src} ]; then mv ${src} ../../${dst}; fi" }
        .join('\n    ')
    """
    mkdir -p input
    ${stage_inputs}

    readzor \\
        ${input_options[mode]} ${staged.collect { name -> "input/${name}" }.join(' ')} \\
        --output readzor_out \\
        --threads ${task.cpus} \\
        --gzip \\
        ${args}

    cd readzor_out/Readzor_results_*
    ${move_outputs}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_prefix = task.ext.prefix ?: "${meta.id}_trimmed"
    reads_out = meta.single_end ? ["${reads_prefix}.fastq.gz"] : ["${reads_prefix}_1.fastq.gz", "${reads_prefix}_2.fastq.gz"]
    def stub_reads = meta.single_end ? reads_out : reads_out + ["${prefix}_1.singles.fastq.gz", "${prefix}_2.singles.fastq.gz"]
    """
    echo ${args}

    for f in ${stub_reads.join(' ')}; do
        echo "" | gzip -n > \$f
    done
    touch ${prefix}.summary.txt
    touch ${prefix}_mqc.json
    touch ${prefix}_table_mqc.json
    touch ${prefix}.log
    """
}

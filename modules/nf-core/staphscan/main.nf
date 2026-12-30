// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process STAPHSCAN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bc/bcdfdb8cd9d80ad2a3f3edda4c72373636e8244fd915b73836464c0e9ea02291/data'
        : 'community.wave.seqera.io/library/staphscan_minimap2_samtools:a0e1f1176ac5492d'}"

    input:
    tuple val(meta), path(seqs)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('staphscan'), eval("staphscan --version | sed 's/staphscan //;'"), emit: versions_staphscan, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def seq_list = seqs instanceof List ? seqs : [seqs]
    def is_fastq = seq_list.every { seq ->
        def name = seq.toString().toLowerCase()
        name.endsWith('.fastq') || name.endsWith('.fq') || name.endsWith('.fastq.gz') || name.endsWith('.fq.gz')
    }
    def is_long_reads = args.contains('--read_type ont') || args.contains('--read_type=ont') || args.contains('--read_type pb') || args.contains('--read_type=pb')
    def input_cmd = ''
    if (!is_fastq) {
        input_cmd = "-i ${seq_list.join(' ')}"
    } else if (is_long_reads) {
        input_cmd = "-lr ${seq_list.join(' ')}"
    } else if (seq_list.size() == 1) {
        input_cmd = "-1 ${seq_list[0]}"
    } else if (!meta.single_end && seq_list.size() == 2) {
        input_cmd = "-1 ${seq_list[0]} -2 ${seq_list[1]}"
    } else {
        input_cmd = "-i ${seq_list.join(' ')}"
    }
    """
    staphscan \\
        ${input_cmd} \\
        -o . \\
        --report ${prefix}_summary.tsv \\
        -t ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_summary.tsv
    """
}

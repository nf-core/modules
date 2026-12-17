// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PARABRICKS_BAM2FQ {
    tag "${meta.id}"
    label 'process_high'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    tuple val(meta), path(bam)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: fastq
    tuple val("${task.process}"), val('parabricks'), eval("pbrun version | grep -m1 '^pbrun:' | sed 's/^pbrun:[[:space:]]*//'"), topic: versions, emit: versions_parabricks

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def ref    = fasta ? "--ref ${fasta}" : ''
    def single = meta.single_end && !args.contains('--out-suffixS') ? '--out-suffixS .fastq.gz' : ''
    """
    pbrun \\
        bam2fq \\
        ${ref} \\
        --in-bam ${bam} \\
        --out-prefix ${prefix} \\
        ${single} \\
        --num-threads ${task.cpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def create_files = meta.single_end
        ? "echo '' | gzip > ${prefix}.fastq.gz"
        : "echo '' | gzip > ${prefix}_1.fastq.gz\n    echo '' | gzip > ${prefix}_2.fastq.gz"
    """
    ${create_files}
    """
}

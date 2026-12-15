// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMETH_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        bwameth_align_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = bwameth_align_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    """
    export BWA_METH_SKIP_TIME_CHECKS=1

    # bwameth.py expects the fasta next to its index files. Build a task-local directory of
    # symlinks instead of writing into the staged index, which is shared by concurrent tasks
    # (and may be read-only).
    mkdir -p bwameth_ref
    for f in ${index}/*; do
        ln -s "../\$f" "bwameth_ref/\$(basename "\$f")"
    done
    ln -sf "../${fasta}" "bwameth_ref/${fasta}"

    bwameth.py \\
        ${args} \\
        -t ${task.cpus} \\
        --reference bwameth_ref/${fasta} \\
        ${reads.join(' ')} \\
        | samtools view ${args2} -@ ${task.cpus} -bhS -o ${prefix}.bam -
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}

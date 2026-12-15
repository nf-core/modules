// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEM3_INDEX {
    tag id
    // NOTE bwa-mem3 builds an FM-index with libsais; peak memory scales with the reference size.
    // `--meth` also builds a converted seed index over twice the text, roughly doubling peak memory.
    memory 280.MB * Math.ceil(fasta.size() / 10000000) * ("${bwamem3_index_args ?: ''}".contains('--meth') ? 2 : 1) * task.attempt

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bwamem3_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("bwamem3"),
    )

    script:
    def prefix = output_prefix ?: "${fasta}"
    def args = bwamem3_index_args ?: ''
    // Without --max-memory, bwa-mem3 holds back max(2 GB, 5%) of the memory it detects, up to half,
    // which leaves too little of a small task's request (e.g. a --meth index of human chr21).
    def max_memory = task.memory && !args.contains('--max-memory') ? "--max-memory ${task.memory.toMega()}M" : ''
    // A --meth build skips the plain FM-index, which `mem --meth` never reads, and writes its scratch FASTA to the work dir.
    def meth_only = args.contains('--meth') && !args.contains('--meth-only') ? '--meth-only' : ''
    def tmp_dir = args.contains('--meth') && !args.contains('--tmp-dir') ? '--tmp-dir .' : ''
    """
    mkdir bwamem3
    bwa-mem3 \\
        index \\
        ${args} \\
        ${meth_only} \\
        ${tmp_dir} \\
        ${max_memory} \\
        -t ${task.cpus} \\
        -p bwamem3/${prefix} \\
        ${fasta}
    """

    stub:
    def prefix = output_prefix ?: "${fasta}"
    def args = bwamem3_index_args ?: ''
    def index_files = args.contains('--meth') ? "{amb,ann,pac,meth.amb,meth.ann,meth.bwt.2bit.64,meth.pac}" : "{amb,ann,bwt.2bit.64,pac}"
    """
    mkdir bwamem3
    touch bwamem3/${prefix}.${index_files}
    """
}

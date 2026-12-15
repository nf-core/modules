// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PHYLOFLASH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        silva_db: Path?,
        univec_db: Path?,
        phyloflash_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${id}*/*"),
    )

    script:
    def args = phyloflash_args ?: ''
    def prefix = output_prefix ?: id
    def input_reads = single_end
        ? "-read1 ${reads[0]} -interleaved"
        : "-read1 ${reads[0]} -read2 ${reads[1]}"

    """
    phyloFlash.pl \\
        ${args} \\
        ${input_reads} \\
        -lib ${prefix} \\
        -dbhome . \\
        -CPUs ${task.cpus}

    mkdir ${prefix}
    mv ${prefix}.* ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/${prefix}.SSU.collection.fasta
    touch ${prefix}/${prefix}.phyloFlash
    """
}

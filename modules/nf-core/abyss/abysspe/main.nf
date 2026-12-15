// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABYSS_ABYSSPE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        merged: Path?,
        kmersize: String,
        abyss_abysspe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        contigs: file("*-contigs.fa.gz"),
        scaffolds: file("*-scaffolds.fa.gz"),
        stats: file("*-stats"),
        log: file("*-abyss.log"),
    )

    script:
    def args = abyss_abysspe_args ?: ''
    def prefix = output_prefix ?: id
    def memory = (task.memory.toGiga() * 8).intdiv(10)

    def input_reads = ""
    if (merged) {
        input_reads = "in='${reads[0]} ${reads[1]}' se='${merged}'"
    }
    else {
        input_reads = "in='${reads[0]} ${reads[1]}'"
    }

    """
    abyss-pe \\
        ${args} \\
        j=${task.cpus} \\
        B=${memory}G \\
        k=${kmersize} \\
        ${input_reads} \\
        name=${prefix} > ${prefix}-abyss.log

    if [ -f ${prefix}-contigs.fa ]; then
        gzip -cn ${prefix}-contigs.fa > ${prefix}-contigs.fa.gz
    fi
    if [ -f ${prefix}-scaffolds.fa ]; then
        gzip -cn ${prefix}-scaffolds.fa > ${prefix}-scaffolds.fa.gz
    fi
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}-contigs.fa.gz
    echo "" | gzip > ${prefix}-scaffolds.fa.gz
    touch ${prefix}-stats
    touch ${prefix}-abyss.log
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UNICYCLER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        shortreads: List<Path>?,
        longreads: List<Path>?,
        unicycler_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        scaffolds: file("*.scaffolds.fa.gz"),
        gfa: file("*.assembly.gfa.gz"),
        log: file("*.log"),
    )

    script:
    def args = unicycler_args ?: ''
    def prefix = output_prefix ?: id
    def short_reads = shortreads ? (single_end ? "-s ${shortreads.join(' ')}" : "-1 ${shortreads[0]} -2 ${shortreads[1]}") : ""
    def long_reads = longreads ? "-l ${longreads.join(' ')}" : ""
    """
    unicycler \\
        --threads ${task.cpus} \\
        ${args} \\
        ${short_reads} \\
        ${long_reads} \\
        --out ./

    mv assembly.fasta ${prefix}.scaffolds.fa
    gzip -n ${prefix}.scaffolds.fa
    mv assembly.gfa ${prefix}.assembly.gfa
    gzip -n ${prefix}.assembly.gfa
    mv unicycler.log ${prefix}.unicycler.log
    """

    stub:
    def prefix = output_prefix ?: id
    """

    echo "" | gzip > ${prefix}.scaffolds.fa.gz
    echo "" | gzip >  ${prefix}.assembly.gfa.gz
    touch ${prefix}.unicycler.log
    """
}

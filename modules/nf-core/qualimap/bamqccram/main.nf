// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUALIMAP_BAMQCCRAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        cram: Path,
        crai: Path,
        gff: Path?,
        fasta: Path,
        fasta_fai: Path,
        qualimap_bamqccram_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
    )

    script:
    def args = qualimap_bamqccram_args ?: ''
    prefix = output_prefix ?: id

    def collect_pairs = single_end ? '' : '--collect-overlap-pairs'
    def memory = "${(task.memory.toMega() * 0.8).intValue()}M"
    def regions = gff ? "--gff ${gff}" : ''

    """
    unset DISPLAY
    mkdir -p tmp
    export _JAVA_OPTIONS=-Djava.io.tmpdir=./tmp

    samtools view -hb -T ${fasta} ${cram} |
    qualimap \\
        --java-mem-size=${memory} \\
        bamqc \\
        ${args} \\
        -bam /dev/stdin \\
        ${regions} \\
        ${collect_pairs} \\
        -outdir ${prefix} \\
        -nt ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    """
}

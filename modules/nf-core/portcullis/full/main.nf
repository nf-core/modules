// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PORTCULLIS_FULL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bed: Path,
        fasta: Path,
        portcullis_full_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pass_junctions_bed: file("*.pass.junctions.bed"),
        pass_junctions_tab: file("*.pass.junctions.tab"),
        log: file("*.portcullis.log"),
        intron_gff: file("*.intron.gff3", optional: true),
        exon_gff: file("*.exon.gff3", optional: true),
        spliced_bam: file("*.spliced.bam", optional: true),
        spliced_bai: file("*.spliced.bam.bai", optional: true),
    )

    script:
    def args = portcullis_full_args ?: ''
    def prefix = output_prefix ?: id
    """
    portcullis \\
        full \\
        ${args} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        -r ${bed} \\
        ${fasta} \\
        ${bam} > ${prefix}.portcullis.log

    cp ${prefix}/3-filt/*.pass.junctions.bed .
    cp ${prefix}/3-filt/*.pass.junctions.tab .
    if [ -f ${prefix}/3-filt/*.pass.junctions.intron.gff3 ] ; then
        cp ${prefix}/3-filt/*.pass.junctions.intron.gff3 .
    fi
    if [ -f ${prefix}/3-filt/*.pass.junctions.exon.gff3 ] ; then
        cp ${prefix}/3-filt/*.pass.junctions.exon.gff3 .
    fi
    if [ -f ${prefix}/2-junc/*.spliced.bam ] ; then
        cp ${prefix}/2-junc/*.spliced.bam.bai .
        cp ${prefix}/2-junc/*.spliced.bam .
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.portcullis.log
    touch ${prefix}.pass.junctions.bed
    touch ${prefix}.pass.junctions.tab
    """
}

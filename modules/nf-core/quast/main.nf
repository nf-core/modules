// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUAST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        consensus: List<Path>,
        fasta: Path?,
        gff: Path?,
        quast_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
        tsv: file("${prefix}.tsv"),
        transcriptome: file("${prefix}_transcriptome.tsv", optional: true),
        misassemblies: file("${prefix}_misassemblies.tsv", optional: true),
        unaligned: file("${prefix}_unaligned.tsv", optional: true),
    )

    script:
    def args = quast_args ?: ''
    prefix = output_prefix ?: id
    def features = gff ? "--features ${gff}" : ''
    def reference = fasta ? "-r ${fasta}" : ''
    """
    quast.py \\
        --output-dir ${prefix} \\
        ${reference} \\
        ${features} \\
        --threads ${task.cpus} \\
        ${args} \\
        ${consensus.join(' ')}

    ln -s ${prefix}/report.tsv ${prefix}.tsv
    [ -f  ${prefix}/contigs_reports/all_alignments_transcriptome.tsv ] && ln -s ${prefix}/contigs_reports/all_alignments_transcriptome.tsv ${prefix}_transcriptome.tsv
    [ -f  ${prefix}/contigs_reports/misassemblies_report.tsv         ] && ln -s ${prefix}/contigs_reports/misassemblies_report.tsv ${prefix}_misassemblies.tsv
    [ -f  ${prefix}/contigs_reports/unaligned_report.tsv             ] && ln -s ${prefix}/contigs_reports/unaligned_report.tsv ${prefix}_unaligned.tsv

    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}/report.tsv
    touch ${prefix}/report.html
    touch ${prefix}/report.pdf
    touch ${prefix}/quast.log
    touch ${prefix}/transposed_report.txt
    touch ${prefix}/transposed_report.tex
    touch ${prefix}/icarus.html
    touch ${prefix}/report.tex
    touch ${prefix}/report.txt

    mkdir -p ${prefix}/basic_stats
    touch ${prefix}/basic_stats/cumulative_plot.pdf
    touch ${prefix}/basic_stats/Nx_plot.pdf
    touch ${prefix}/basic_stats/genome_GC_content_plot.pdf
    touch ${prefix}/basic_stats/GC_content_plot.pdf

    mkdir -p ${prefix}/icarus_viewers
    touch ${prefix}/icarus_viewers/contig_size_viewer.html

    ln -s ${prefix}/report.tsv ${prefix}.tsv

    if [ ${fasta?.name ?: ''} ]; then
        touch ${prefix}/basic_stats/NGx_plot.pdf
        touch ${prefix}/basic_stats/gc.icarus.txt

        mkdir -p ${prefix}/aligned_stats
        touch ${prefix}/aligned_stats/NAx_plot.pdf
        touch ${prefix}/aligned_stats/NGAx_plot.pdf
        touch ${prefix}/aligned_stats/cumulative_plot.pdf

        mkdir -p ${prefix}/contigs_reports
        touch ${prefix}/contigs_reports/all_alignments_transcriptome.tsv
        touch ${prefix}/contigs_reports/contigs_report_transcriptome.mis_contigs.info
        touch ${prefix}/contigs_reports/contigs_report_transcriptome.stderr
        touch ${prefix}/contigs_reports/contigs_report_transcriptome.stdout
        touch ${prefix}/contigs_reports/contigs_report_transcriptome.unaligned.info
        mkdir -p ${prefix}/contigs_reports/minimap_output
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.coords
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.coords.filtered
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.coords_tmp
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.sf
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.unaligned
        touch ${prefix}/contigs_reports/minimap_output/transcriptome.used_snps
        touch ${prefix}/contigs_reports/misassemblies_frcurve_plot.pdf
        touch ${prefix}/contigs_reports/misassemblies_plot.pdf
        touch ${prefix}/contigs_reports/misassemblies_report.tex
        touch ${prefix}/contigs_reports/misassemblies_report.tsv
        touch ${prefix}/contigs_reports/misassemblies_report.txt
        touch ${prefix}/contigs_reports/transcriptome.mis_contigs.fa
        touch ${prefix}/contigs_reports/transposed_report_misassemblies.tex
        touch ${prefix}/contigs_reports/transposed_report_misassemblies.tsv
        touch ${prefix}/contigs_reports/transposed_report_misassemblies.txt
        touch ${prefix}/contigs_reports/unaligned_report.tex
        touch ${prefix}/contigs_reports/unaligned_report.tsv
        touch ${prefix}/contigs_reports/unaligned_report.txt

        mkdir -p ${prefix}/genome_stats
        touch ${prefix}/genome_stats/genome_info.txt
        touch ${prefix}/genome_stats/transcriptome_gaps.txt
        touch ${prefix}/icarus_viewers/alignment_viewer.html

        ln -sf ${prefix}/contigs_reports/misassemblies_report.tsv ${prefix}_misassemblies.tsv
        ln -sf ${prefix}/contigs_reports/unaligned_report.tsv ${prefix}_unaligned.tsv
        ln -sf ${prefix}/contigs_reports/all_alignments_transcriptome.tsv ${prefix}_transcriptome.tsv

    fi

    if ([ ${fasta?.name ?: ''} ] && [ ${gff?.name ?: ''} ]); then
        touch ${prefix}/genome_stats/features_cumulative_plot.pdf
        touch ${prefix}/genome_stats/features_frcurve_plot.pdf
    fi

    """
}

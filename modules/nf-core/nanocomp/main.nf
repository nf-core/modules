// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOCOMP {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        filelist: List<Path>,
        nanocomp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report_html: file("*NanoComp-report.html"),
        lengths_violin_html: file("*NanoComp_lengths_violin.html"),
        log_length_violin_html: file("*NanoComp_log_length_violin.html"),
        n50_html: file("*NanoComp_N50.html"),
        number_of_reads_html: file("*NanoComp_number_of_reads.html"),
        overlay_histogram_html: file("*NanoComp_OverlayHistogram.html"),
        overlay_histogram_normalized_html: file("*NanoComp_OverlayHistogram_Normalized.html"),
        overlay_log_histogram_html: file("*NanoComp_OverlayLogHistogram.html"),
        overlay_log_histogram_normalized_html: file("*NanoComp_OverlayLogHistogram_Normalized.html"),
        total_throughput_html: file("*NanoComp_total_throughput.html"),
        quals_violin_html: file("*NanoComp_quals_violin.html", optional: true),
        overlay_histogram_identity_html: file("*NanoComp_OverlayHistogram_Identity.html", optional: true),
        overlay_histogram_phredscore_html: file("*NanoComp_OverlayHistogram_PhredScore.html", optional: true),
        percent_identity_violin_html: file("*NanoComp_percentIdentity_violin.html", optional: true),
        active_pores_over_time_html: file("*NanoComp_ActivePoresOverTime.html", optional: true),
        cumulative_yield_plot_gigabases_html: file("*NanoComp_CumulativeYieldPlot_Gigabases.html", optional: true),
        sequencing_speed_over_time_html: file("*NanoComp_sequencing_speed_over_time.html", optional: true),
        stats_txt: file("*NanoStats.txt"),
    )

    script:
    def args = nanocomp_args ?: ''
    def prefix = output_prefix ?: id

    //determine input file type
    def filetypes = []
    filelist.each { file ->
        def tokenized_filename = file.name.tokenize('.')
        if (tokenized_filename.size() < 2) {
            error("Every input file to nanocomp has to have a file ending.")
        }

        def extension_found = false

        // Skip the first part (actual filename) and check extensions
        tokenized_filename
            .tail()
            .each { namepart ->
                if (namepart && !extension_found) {
                    if (["fq", "fastq"].contains(namepart)) {
                        filetypes += ["fastq"]
                        extension_found = true
                    }
                    else if (["fasta", "fna", "ffn", "faa", "frn", "fa"].contains(namepart)) {
                        filetypes += ["fasta"]
                        extension_found = true
                    }
                    else if (namepart == "bam") {
                        filetypes += ["bam"]
                        extension_found = true
                    }
                    else if (namepart == "txt") {
                        filetypes += ["summary"]
                        extension_found = true
                    }
                }
            }

        if (!extension_found) {
            error("There was no suitable filetype found for ${file.name}. NanoComp only accepts fasta (fasta, fna, ffn, faa, frn, fa), fastq (fastq, fq), bam and Nanopore sequencing summary (txt).")
        }
    }

    filetypes = filetypes.toUnique().toList()
    if (filetypes.size() < 1) {
        error("There was no suitable filetype found in NanoComp input. Please use fasta, fastq, bam or Nanopore sequencing summary.")
    }
    if (filetypes.size() > 1) {
        error("You gave different filetypes to NanoComp. Please use only *one* of fasta, fastq, bam or Nanopore sequencing summary.")
    }
    filetype = filetypes[0]

    """
    NanoComp \\
        --${filetype} ${filelist.join(' ')} \\
        --threads ${task.cpus} \\
        --prefix "${prefix}_" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_NanoComp_lengths_violin.html
    touch ${prefix}_NanoComp_log_length_violin.html
    touch ${prefix}_NanoComp_N50.html
    touch ${prefix}_NanoComp_number_of_reads.html
    touch ${prefix}_NanoComp_OverlayHistogram.html
    touch ${prefix}_NanoComp_OverlayHistogram_Normalized.html
    touch ${prefix}_NanoComp_OverlayLogHistogram.html
    touch ${prefix}_NanoComp_OverlayLogHistogram_Normalized.html
    touch ${prefix}_NanoComp-report.html
    touch ${prefix}_NanoComp_total_throughput.html
    touch ${prefix}_NanoComp_quals_violin.html
    touch ${prefix}_NanoComp_OverlayHistogram_Identity.html
    touch ${prefix}_NanoComp_OverlayHistogram_PhredScore.html
    touch ${prefix}_NanoComp_percentIdentity_violin.html
    touch ${prefix}_NanoComp_ActivePoresOverTime.html
    touch ${prefix}_NanoComp_CumulativeYieldPlot_Gigabases.html
    touch ${prefix}_NanoComp_sequencing_speed_over_time.html
    touch ${prefix}_NanoStats.txt
    """
}

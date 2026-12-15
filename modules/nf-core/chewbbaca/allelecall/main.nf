// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHEWBBACA_ALLELECALL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Set<Path>,
        scheme: Path,
        chewbbaca_allelecall_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'input_dir/*'

    output:
    record(
        id: id,
        stats: file("*_results_statistics.tsv"),
        contigs_info: file("*_results_contigsInfo.tsv"),
        alleles: file("*_results_alleles.tsv"),
        log: file("*_logging_info.txt"),
        paralogous_counts: file("*_paralogous_counts.tsv", optional: true),
        paralogous_loci: file("*_paralogous_loci.tsv", optional: true),
        cds_coordinates: file("*_cds_coordinates.tsv", optional: true),
        invalid_cds: file("*_invalid_cds.txt", optional: true),
        loci_summary_stats: file("*_loci_summary_stats.tsv", optional: true),
    )

    script:
    def args = chewbbaca_allelecall_args ?: ''
    def prefix = output_prefix ?: id

    """
    chewie \\
        AlleleCall \\
        --cpu ${task.cpus} \\
        ${args} \\
        --input-files input_dir \\
        --schema-directory ${scheme} \\
        --output-directory results

    mv results/results_statistics.tsv ${prefix}_results_statistics.tsv
    mv results/results_contigsInfo.tsv ${prefix}_results_contigsInfo.tsv
    mv results/results_alleles.tsv ${prefix}_results_alleles.tsv
    mv results/logging_info.txt ${prefix}_logging_info.txt

    # Handle optional output files
    [ -f results/paralogous_counts.tsv ] && mv results/paralogous_counts.tsv ${prefix}_paralogous_counts.tsv
    [ -f results/paralogous_loci.tsv ] && mv results/paralogous_loci.tsv ${prefix}_paralogous_loci.tsv
    [ -f results/cds_coordinates.tsv ] && mv results/cds_coordinates.tsv ${prefix}_cds_coordinates.tsv
    [ -f results/invalid_cds.txt ] && mv results/invalid_cds.txt ${prefix}_invalid_cds.txt
    [ -f results/loci_summary_stats.tsv ] && mv results/loci_summary_stats.tsv ${prefix}_loci_summary_stats.tsv
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_results_statistics.tsv
    touch ${prefix}_results_contigsInfo.tsv
    touch ${prefix}_results_alleles.tsv
    touch ${prefix}_logging_info.txt

    # Optional files
    touch ${prefix}_paralogous_counts.tsv
    touch ${prefix}_paralogous_loci.tsv
    touch ${prefix}_cds_coordinates.tsv
    touch ${prefix}_invalid_cds.txt
    touch ${prefix}_loci_summary_stats.tsv
    """
}

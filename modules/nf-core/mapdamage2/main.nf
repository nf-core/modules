// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAPDAMAGE2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        mapdamage2_args: String?
    )

    output:
    record(
        id: id,
        runtime_log: file("results_*/Runtime_log.txt"),
        fragmisincorporation_plot: file("results_*/Fragmisincorporation_plot.pdf", optional: true),
        length_plot: file("results_*/Length_plot.pdf", optional: true),
        misincorporation: file("results_*/misincorporation.txt", optional: true),
        lgdistribution: file("results_*/lgdistribution.txt", optional: true),
        dnacomp: file("results_*/dnacomp.txt", optional: true),
        stats_out_mcmc_hist: file("results_*/Stats_out_MCMC_hist.pdf", optional: true),
        stats_out_mcmc_iter: file("results_*/Stats_out_MCMC_iter.csv", optional: true),
        stats_out_mcmc_trace: file("results_*/Stats_out_MCMC_trace.pdf", optional: true),
        stats_out_mcmc_iter_summ_stat: file("results_*/Stats_out_MCMC_iter_summ_stat.csv", optional: true),
        stats_out_mcmc_post_pred: file("results_*/Stats_out_MCMC_post_pred.pdf", optional: true),
        stats_out_mcmc_correct_prob: file("results_*/Stats_out_MCMC_correct_prob.csv", optional: true),
        dnacomp_genome: file("results_*/dnacomp_genome.csv", optional: true),
        rescaled: file("results_*/*rescaled.bam", optional: true),
        pctot_freq: file("results_*/5pCtoT_freq.txt", optional: true),
        pgtoa_freq: file("results_*/3pGtoA_freq.txt", optional: true),
        fasta: file("results_*/*.fasta", optional: true),
        folder: file("*/", type: 'dir', optional: true),
    )

    script:
    def args = mapdamage2_args ?: ''
    """
    mapDamage \\
        ${args} \\
        -i ${bam} \\
        -r ${fasta}
    """

    stub:
    """
    mkdir -p results_${bam.baseName}
    cd results_${bam.baseName}
    touch Runtime_log.txt

    touch Fragmisincorporation_plot.pdf
    touch Length_plot.pdf

    touch misincorporation.txt
    touch lgdistribution.txt

    touch Stats_out_MCMC_{hist.pdf,iter.csv,trace.pdf,iter_summ_stat.csv,post_pred.pdf,correct_prob.csv}

    touch dnacomp_genome.csv
    touch dnacomp.txt

    touch 5pCtoT_freq.txt
    touch 3pGtoA_freq.txt
    """
}

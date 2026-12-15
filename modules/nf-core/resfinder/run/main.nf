// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RESFINDER_RUN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>?,
        fasta: Path?,
        db_point: Path?,
        db_res: Path?,
        resfinder_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        disinfinder_kma: file("disinfinder_kma", type: 'dir', optional: true),
        pheno_table_species: file("pheno_table_species.txt", optional: true),
        pheno_table: file("pheno_table.txt", optional: true),
        pointfinder_kma: file("pointfinder_kma", type: 'dir', optional: true),
        pointfinder_prediction: file("PointFinder_prediction.txt", optional: true),
        pointfinder_results: file("PointFinder_results.txt", optional: true),
        pointfinder_table: file("PointFinder_table.txt", optional: true),
        resfinder_hit_in_genome_seq: file("ResFinder_Hit_in_genome_seq.fsa", optional: true),
        resfinder_blast: file("resfinder_blast", type: 'dir', optional: true),
        resfinder_kma: file("resfinder_kma", type: 'dir', optional: true),
        resfinder_resistance_gene_seq: file("ResFinder_Resistance_gene_seq.fsa", optional: true),
        resfinder_results_table: file("ResFinder_results_table.txt", optional: true),
        resfinder_results_tab: file("ResFinder_results_tab.txt", optional: true),
        resfinder_results: file("ResFinder_results.txt", optional: true),
    )

    script:
    def args = resfinder_run_args ?: ''

    def input = ""
    if (fastq) {
        input = "-ifq " + fastq.join(" ")
    }
    else if (fasta) {
        input = "-ifa ${fasta}"
    }

    def db = ""
    if (db_res) {
        db = "-db_res ${db_res}"
    }
    if (db_point) {
        db = "${db} -db_point ${db_point}"
    }
    """
    run_resfinder.py \\
        ${args} \\
        ${input} \\
        ${db}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir resfinder_kma
    touch ${prefix}.json \\
        pheno_table.txt \\
        ResFinder_Hit_in_genome_seq.fsa \\
        ResFinder_Resistance_gene_seq.fsa \\
        ResFinder_results_table.txt \\
        ResFinder_results_tab.txt \\
        ResFinder_results.txt
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IPHOP_PREDICT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        iphop_db: Path,
        iphop_predict_args: String?
    )

    output:
    record(
        id: id,
        iphop_genus: file("Host_prediction_to_genus_m*.csv"),
        iphop_genome: file("Host_prediction_to_genome_m*.csv"),
        iphop_detailed_output: file("Detailed_output_by_tool.csv"),
    )

    script:
    def args = iphop_predict_args ?: ''
    """
    export PERL5LIB=/usr/local/lib/perl5/site_perl/5.22.0
    iphop \\
        predict \\
        --fa_file ${fasta} \\
        --out_dir iphop_results \\
        --db_dir ${iphop_db} \\
        --num_threads ${task.cpus} \\
        ${args}

    mv iphop_results/Host_prediction_to_genus_m*.csv .
    mv iphop_results/Host_prediction_to_genome_m*.csv .
    mv iphop_results/Detailed_output_by_tool.csv .
    """

    stub:
    def args = iphop_predict_args ?: ''
    def min_score = args.contains('--min_score') ? args.replaceFirst(/^.*?--min_score /, '') : '90'
    """
    mkdir -p iphop_results
    touch Host_prediction_to_genus_m${min_score}.csv
    touch Host_prediction_to_genome_m${min_score}.csv
    touch Detailed_output_by_tool.csv
    """
}

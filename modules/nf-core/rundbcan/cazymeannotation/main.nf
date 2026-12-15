// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RUNDBCAN_CAZYMEANNOTATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_raw_data: Path,
        dbcan_db: Path,
        rundbcan_cazymeannotation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cazyme_annotation: file("${prefix}_overview.tsv"),
        dbcanhmm_results: file("${prefix}_dbCAN_hmm_results.tsv"),
        dbcansub_results: file("${prefix}_dbCANsub_hmm_results.tsv"),
        dbcandiamond_results: file("${prefix}_diamond.out"),
    )

    script:
    def args = rundbcan_cazymeannotation_args ?: ''
    prefix = output_prefix ?: id
    """
    run_dbcan CAZyme_annotation \\
        --mode protein \\
        --db_dir ${dbcan_db} \\
        --input_raw_data ${input_raw_data} \\
        --output_dir . \\
        --threads ${task.cpus} \\
        ${args}

    mv overview.tsv ${prefix}_overview.tsv
    mv dbCAN_hmm_results.tsv ${prefix}_dbCAN_hmm_results.tsv
    mv dbCANsub_hmm_results.tsv ${prefix}_dbCANsub_hmm_results.tsv
    mv diamond.out ${prefix}_diamond.out
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_overview.tsv
    touch ${prefix}_dbCAN_hmm_results.tsv
    touch ${prefix}_dbCANsub_hmm_results.tsv
    touch ${prefix}_diamond.out
    """
}

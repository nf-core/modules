// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STARAMR_SEARCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome_fasta: Path,
        staramr_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results_xlsx: file("*_results/results.xlsx"),
        summary_tsv: file("*_results/summary.tsv"),
        detailed_summary_tsv: file("*_results/detailed_summary.tsv"),
        resfinder_tsv: file("*_results/resfinder.tsv"),
        plasmidfinder_tsv: file("*_results/plasmidfinder.tsv"),
        mlst_tsv: file("*_results/mlst.tsv"),
        settings_txt: file("*_results/settings.txt"),
        pointfinder_tsv: file("*_results/pointfinder.tsv", optional: true),
    )

    script:
    def args = staramr_search_args ?: ''
    def prefix = output_prefix ?: id
    def is_gzipped = genome_fasta.getName().endsWith(".gz") ? true : false
    def genome_uncompressed_name = genome_fasta.getName().replace(".gz", "")
    """
    if [ "${is_gzipped}" = "true" ]; then
        gzip -c -d ${genome_fasta} > ${genome_uncompressed_name}
    fi

    staramr \\
        search \\
        ${args} \\
        --nprocs ${task.cpus} \\
        -o ${prefix}_results \\
        ${genome_uncompressed_name}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}_results
    touch ${prefix}_results/results.xlsx
    touch ${prefix}_results/{summary,detailed_summary,resfinder,pointfinder,plasmidfinder,mlst}.tsv
    touch ${prefix}_results/settings.txt
    """
}

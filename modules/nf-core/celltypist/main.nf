nextflow.enable.types = true

process CELLTYPIST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        h5ad: Path,
        over_clustering: Path?,
        gene_file: Path?,
        cell_file: Path?,
        model: Path,
        celltypist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predicted_labels: file("${prefix}_predicted_labels.csv", optional: true),
        decision_matrix: file("${prefix}_decision_matrix.csv", optional: true),
        probability_matrix: file("${prefix}_probability_matrix.csv", optional: true),
        xlsx: file("${prefix}_annotation_result.xlsx", optional: true),
        plots: files("*.pdf", optional: true),
    )

    script:
    def args = celltypist_args ?: ''
    prefix = output_prefix ?: id
    def over_clustering_arg = over_clustering ? "--over-clustering ${over_clustering}" : ''
    def gene_file_arg = gene_file ? "--gene-file ${gene_file}" : ''
    def cell_file_arg = cell_file ? "--cell-file ${cell_file}" : ''
    """
    # Home is read-only in some containers, so keep CellTypist's cache and plotting files in the work directory
    export CELLTYPIST_FOLDER=./celltypist_cache
    export MPLCONFIGDIR=./tmp/mpl
    export NUMBA_CACHE_DIR=./tmp/numba

    celltypist \\
        ${args} \\
        ${over_clustering_arg} \\
        ${gene_file_arg} \\
        ${cell_file_arg} \\
        --indata ${h5ad} \\
        --model ${model} \\
        --outdir . \\
        --prefix ${prefix}_
    """

    stub:
    def args = celltypist_args ?: ''
    prefix = output_prefix ?: id
    def tables = args.contains('--xlsx') ? "${prefix}_annotation_result.xlsx" : "${prefix}_predicted_labels.csv ${prefix}_decision_matrix.csv ${prefix}_probability_matrix.csv"
    def plots = args.contains('--plot-results') ? "${prefix}_predicted_labels.pdf" : ''
    """
    touch ${tables} ${plots}
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIANN {
    tag id
    label 'process_high'

    container 'docker.io/biocontainers/diann:v1.8.1_cv1'

    input:
    record(
        id: String,
        ms_files: List<Path>?,
        ms_file_names: List<String>?,
        fasta: Path?,
        library: Path?,
        quant: Set<Path>?,
        diann_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs quant, 'quant/*'

    output:
    record(
        id: id,
        // Library outputs
        predict_speclib: file("${prefix}.predicted.speclib", optional: true),
        final_speclib: file("${prefix}.speclib", optional: true),
        skyline_speclib: file("${prefix}.tsv.skyline.speclib", optional: true),
        // Quantification outputs
        diann_quant: file("*.quant", optional: true),
        // Report outputs (from final quantification)
        main_report: file("${prefix}.tsv", optional: true),
        report_parquet: file("${prefix}.parquet", optional: true),
        report_manifest: file("${prefix}.manifest.txt", optional: true),
        protein_description: file("${prefix}.protein_description.tsv", optional: true),
        report_stats: file("${prefix}.stats.tsv", optional: true),
        pr_matrix: file("${prefix}.pr_matrix.tsv", optional: true),
        pg_matrix: file("${prefix}.pg_matrix.tsv", optional: true),
        gg_matrix: file("${prefix}.gg_matrix.tsv", optional: true),
        unique_gene_matrix: file("${prefix}.unique_genes_matrix.tsv", optional: true),
        // Common outputs
        log: file("*.log.txt"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DIANN module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = diann_args ?: ''
    prefix = output_prefix ?: id ?: "diann"

    // Handle MS files input: two modes depending on whether we need actual files or just names
    // - ms_files: Actual file paths - used when DIA-NN needs to read raw MS data
    // - ms_file_names: Just basenames - used with --use-quant when DIA-NN only needs file names
    //   to match against preprocessed .quant files in quant/ directory, avoiding unnecessary file staging
    def ms_input = ''
    if (ms_files != null && !ms_files.isEmpty()) {
        ms_input = ms_files.collect { ms_file -> "--f ${ms_file}" }.join(' ')
    }
    else if (ms_file_names != null && !ms_file_names.isEmpty()) {
        ms_input = ms_file_names.collect { ms_file -> "--f ${ms_file}" }.join(' ')
    }

    def fasta_input = fasta != null ? "--fasta ${fasta}" : ''
    def lib_input = library != null ? "--lib ${library}" : ''

    // When quant files are provided, set temp directory and enable --use-quant
    // These flags must be used together: --temp points to quant files, --use-quant tells DIA-NN to use them
    def quant_args = quant != null && !quant.isEmpty() ? "--temp ./quant/ --use-quant" : "--temp ./"

    """
    diann \\
        ${ms_input} \\
        ${fasta_input} \\
        ${lib_input} \\
        --threads ${task.cpus} \\
        --out-lib ${prefix} \\
        --out ${prefix}.tsv \\
        ${quant_args} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DIANN module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id ?: "diann"

    """
    # Library outputs
    touch ${prefix}.predicted.speclib
    touch ${prefix}.speclib
    touch ${prefix}.tsv
    touch ${prefix}.tsv.skyline.speclib

    # Quant outputs
    touch ${prefix}.quant

    # Report outputs
    touch ${prefix}.tsv
    touch ${prefix}.parquet
    touch ${prefix}.manifest.txt
    touch ${prefix}.protein_description.tsv
    touch ${prefix}.stats.tsv
    touch ${prefix}.pr_matrix.tsv
    touch ${prefix}.pg_matrix.tsv
    touch ${prefix}.gg_matrix.tsv
    touch ${prefix}.unique_genes_matrix.tsv

    # Common outputs
    touch ${prefix}.log.txt
    """
}

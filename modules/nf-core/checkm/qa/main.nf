// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKM_QA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        analysis_dir: Path,
        marker_file: Path,
        coverage_file: Path?,
        exclude_marker_file: Path?,
        db: Path?,
        checkm_qa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("${prefix}.txt", optional: true),
        fasta: file("${prefix}.fasta", optional: true),
    )

    script:
    def args = checkm_qa_args ?: ''
    prefix = output_prefix ?: id
    def checkm_db = db ? "export CHECKM_DATA_PATH=${db}" : ""
    def suffix = args ==~ /.*-o 9.*|.*--out_file 9.*/ ? "fasta" : "txt"
    def coverage = coverage_file && coverage_file.isFile() ? "--coverage_file ${coverage_file}" : ""
    def exclude = exclude_marker_file && exclude_marker_file.isFile() ? "--exclude_markers ${exclude_marker_file}" : ""
    """
    ${checkm_db}

    checkm \\
        qa \\
        --threads ${task.cpus} \\
        --file ${prefix}.${suffix} \\
        ${marker_file} \\
        ${analysis_dir} \\
        ${coverage} \\
        ${exclude} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p checkm_dummy_db
    export CHECKM_DATA_PATH=\$PWD/checkm_dummy_db
    touch ${prefix}.txt ${prefix}.fasta
    """
}

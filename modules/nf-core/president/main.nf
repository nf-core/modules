// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESIDENT {
    tag "${fasta}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        reference: Path,
        compress: Boolean?,
        president_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        valid_fasta: file("${prefix}_valid.fasta*"),
        invalid_fasta: file("${prefix}_invalid.fasta*"),
        report: file("*.tsv"),
        log: file("*.log"),
    )

    script:
    def args = president_args ?: ''
    prefix = output_prefix ?: id
    if ("${fasta}" == "${reference}") {
        error("Input and reference names are the same!")
    }
    if ("${fasta}" == "${prefix}_valid.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${fasta}" == "${prefix}_invalid.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${fasta}" == "${prefix}_valid.fasta.gz" && compress) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${fasta}" == "${prefix}_invalid.fasta.gz" && compress) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    president \\
        --query ${fasta} \\
        --reference ${reference} \\
        --path . \\
        --threads ${task.cpus} \\
        --prefix "${prefix}_" \\
        ${args}

    if [ "${compress}" = true ] ; then
        gzip ${prefix}*.fasta;
    fi
    """

    stub:
    prefix = output_prefix ?: id
    compress_command = compress ? "gzip ${prefix}*.fasta" : ""

    """
    touch ${prefix}_report.tsv
    touch ${prefix}_president_logger.log
    touch ${prefix}_valid.fasta
    touch ${prefix}_invalid.fasta
    ${compress_command}
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GALAH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bins: List<Path>,
        qc_table: Path?,
        qc_format: String?,
        galah_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        dereplicated_bins: files("${prefix}/*"),
    )

    script:
    def args = galah_args ?: ''
    prefix = output_prefix ?: id
    def qc_input = ""
    if (qc_format == "checkm2") {
        qc_input = "--checkm2-quality-report ${qc_table}"
    }
    else if (qc_format == "checkm") {
        qc_input = "--checkm-tab-table ${qc_table}"
    }
    else if (qc_format == "genome-info") {
        qc_input = "--genome-info ${qc_table}"
    }
    """
    galah cluster \\
        --threads ${task.cpus} \\
        --genome-fasta-files ${bins.join(' ')} \\
        ${qc_input} \\
        --output-cluster-definition ${prefix}.tsv \\
        --output-representative-fasta-directory ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    touch ${prefix}/test.fa
    touch ${prefix}.tsv
    """
}

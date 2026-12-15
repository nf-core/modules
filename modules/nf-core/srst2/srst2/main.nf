// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SRST2_SRST2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq_s: List<Path>,
        db: Path,
        db_type: String,
        srst2_srst2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gene_results: files("*_genes_*_results.txt", optional: true),
        fullgene_results: files("*_fullgenes_*_results.txt", optional: true),
        mlst_results: files("*_mlst_*_results.txt", optional: true),
        pileup: files("*.pileup"),
        sorted_bam: files("*.sorted.bam"),
    )

    script:
    def args = srst2_srst2_args ?: ""
    def prefix = output_prefix ?: id
    def read_s = single_end ? "--input_se ${fastq_s.join(' ')}" : "--input_pe ${fastq_s[0]} ${fastq_s[1]}"
    if (db_type == "gene") {
        database = "--gene_db ${db}"
    }
    else if (db_type == "mlst") {
        database = "--mlst_db ${db}"
    }
    else {
        error("Please set input[1] to either \"gene\" or \"mlst\"")
    }
    """
    srst2 \\
        ${read_s} \\
        --threads ${task.cpus} \\
        --output ${prefix} \\
        ${database} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def db_name = db.baseName
    if (db_type == "gene") {
        db_cmd = "touch ${prefix}__genes__${db_name}__results.txt ${prefix}__fullgenes__${db_name}__results.txt"
    }
    else if (db_type == "mlst") {
        db_cmd = "touch ${prefix}__mlst__${db_name}__results.txt"
    }
    else {
        error("Please set input[1] to either \"gene\" or \"mlst\"")
    }
    """
    touch ${prefix}.pileup
    touch ${prefix}.sorted.bam
    ${db_cmd}
    """
}

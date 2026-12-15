nextflow.enable.types = true

process SPOLIGOTYPER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        db: Path?,
        sit_db: Path?,
        spoligotyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}_spoligotyping.txt"),
        json: file("${prefix}_spoligotyping.json"),
        pdf: file("${prefix}_spoligotyping.pdf", optional: true),
        multiqc: file("${prefix}_spoligotyping_mqc.json"),
    )

    script:
    def args = spoligotyper_args ?: ''
    prefix = output_prefix ?: id
    // Reads (single-end or paired-end) or an assembly: spoligotyper detects the file type
    def input = reads.size() == 2 ? "-r1 \"${reads[0]}\" -r2 \"${reads[1]}\"" : "-r1 \"${reads.join(' ')}\""
    // Optional databases: the Mbovis.org spoligotype database included with spoligotyper and no SIT database by default
    def db_arg = db ? "--db \"${db}\"" : ''
    def sit_db_arg = sit_db ? "--sit-db \"${sit_db}\"" : ''
    """
    spoligotyper \\
        ${args} \\
        ${input} \\
        ${db_arg} \\
        ${sit_db_arg} \\
        --sample "${prefix}" \\
        --output . \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}_spoligotyping.txt" "${prefix}_spoligotyping.json" "${prefix}_spoligotyping.pdf" "${prefix}_spoligotyping_mqc.json"
    """
}

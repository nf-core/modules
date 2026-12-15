nextflow.enable.types = true

process CCNV_REFERENCE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cohort_yaml: Path?,
        cohort_ccnv: Set<Path>?,
        fasta: Path?,
        fai: Path?,
        mappability: Path?,
        gc_content: Path?,
        gc_content_index: Path?,
        ccnv_reference_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ccnv: file("*.ccnv"),
        qc_json: file("*_qc.json", optional: true),
    )

    script:
    def args = ccnv_reference_args ?: ''
    def gc_cmd = gc_content ? "--gc ${gc_content}" : ""
    def input_cmd = cohort_yaml && cohort_ccnv ? "--samplesheet ${cohort_yaml}" : "--fasta ${fasta}"
    def mappability_cmd = mappability ? "--mappability ${mappability}" : ""
    def prefix = output_prefix ?: id

    """
    ccnv reference \\
        ${args} \\
        ${gc_cmd} \\
        ${input_cmd} \\
        ${mappability_cmd} \\
        --prefix ${prefix} \\
        --threads ${task.cpus}
    """

    stub:
    def args = ccnv_reference_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.ccnv
    touch ${prefix}_qc.json
    """
}

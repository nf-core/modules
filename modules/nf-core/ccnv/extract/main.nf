nextflow.enable.types = true

process CCNV_EXTRACT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        reads_index: Path?,
        fasta: Path?,
        fai: Path?,
        ccnv_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ccnv: file("*.ccnv"),
    )

    script:
    def args = ccnv_extract_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_arg = fasta ? "--fasta ${fasta}" : ""

    if (!reads_index) {
        error("CCNV_EXTRACT: Missing reads index file")
    }
    """
    ccnv extract\\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${fasta_arg} \\
        ${args} \\
        ${reads}
    """

    stub:
    def args = ccnv_extract_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.ccnv
    """
}

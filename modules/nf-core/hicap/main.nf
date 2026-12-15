// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HICAP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        database_dir: Path?,
        model_fp: Path?,
        hicap_args: String?
    )

    output:
    record(
        id: id,
        gbk: file("*.gbk", optional: true),
        svg: file("*.svg", optional: true),
        tsv: file("*.tsv", optional: true)
    )

    script:
    def args = hicap_args ?: ''
    def database_args = database_dir ? "--database_dir ${database_dir}" : ""
    def model_args = model_fp ? "--model_fp ${model_fp}" : ""
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi
    hicap \\
        --query_fp ${fasta_name} \\
        ${database_args} \\
        ${model_args} \\
        ${args} \\
        --threads ${task.cpus} \\
        -o ./
    """

    stub:
    def fasta_name = fasta.name.tokenize('.')[0]
    """
    touch ${fasta_name}.gbk
    touch ${fasta_name}.svg
    touch ${fasta_name}.tsv
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROKKA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        proteins: Path?,
        prodigal_tf: Path?,
        prokka_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("${prefix}/*.gff"),
        gbk: file("${prefix}/*.gbk"),
        fna: file("${prefix}/*.fna"),
        faa: file("${prefix}/*.faa"),
        ffn: file("${prefix}/*.ffn"),
        sqn: file("${prefix}/*.sqn"),
        fsa: file("${prefix}/*.fsa"),
        tbl: file("${prefix}/*.tbl"),
        err: file("${prefix}/*.err"),
        log: file("${prefix}/*.log"),
        txt: file("${prefix}/*.txt"),
        tsv: file("${prefix}/*.tsv"),
    )

    script:
    def args = prokka_args ?: ''
    prefix = output_prefix ?: id
    def input = "${fasta}".replaceFirst(/\.gz$/, '')
    def decompress = fasta.extension == "gz" ? "gunzip -c ${fasta} > ${input}" : ""
    def cleanup = fasta.extension == "gz" ? "rm ${input}" : ""
    def proteins_opt = proteins ? "--proteins ${proteins}" : ""
    def prodigal_tf_in = prodigal_tf ? "--prodigaltf ${prodigal_tf}" : ""
    """
    ${decompress}

    prokka \\
        ${args} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${proteins_opt} \\
        ${prodigal_tf_in} \\
        ${input}

    ${cleanup}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/${prefix}.gff
    touch ${prefix}/${prefix}.gbk
    touch ${prefix}/${prefix}.fna
    touch ${prefix}/${prefix}.faa
    touch ${prefix}/${prefix}.ffn
    touch ${prefix}/${prefix}.sqn
    touch ${prefix}/${prefix}.fsa
    touch ${prefix}/${prefix}.tbl
    touch ${prefix}/${prefix}.err
    touch ${prefix}/${prefix}.log
    touch ${prefix}/${prefix}.txt
    touch ${prefix}/${prefix}.tsv
    touch ${prefix}/${prefix}.gff
    """
}

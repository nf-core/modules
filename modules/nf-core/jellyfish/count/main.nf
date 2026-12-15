// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JELLYFISH_COUNT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        kmer_length: Integer,
        size: String,
        jellyfish_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        jf: file("${prefix}.jf"),
    )

    script:
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")
    def args = jellyfish_count_args ?: ''
    prefix = output_prefix ?: id
    """
    if [ "${is_compressed}" == "true" ]; then
    gzip -c -d ${fasta} > ${fasta_name}
    fi
    jellyfish \\
        count \\
        ${args} \\
        -m ${kmer_length} \\
        -s ${size} \\
        -t ${task.cpus} \\
        -o ${prefix}.jf \\
        ${fasta_name}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.jf
    """
}

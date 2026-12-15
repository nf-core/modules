// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ECTYPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        ectyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        tsv: file("*.tsv"),
        txt: file("*.txt"),
    )

    script:
    def args = ectyper_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    ectyper \\
        ${args} \\
        --cores ${task.cpus} \\
        --output ./ \\
        --input ${fasta_name}

    mv output.tsv ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.log
    touch ${prefix}.tsv
    touch ${prefix}.txt
    """
}

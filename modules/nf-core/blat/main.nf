// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        subject: Path,
        blat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        psl: file("*.psl"),
    )

    script:
    def args = blat_args ?: ''
    def prefix = output_prefix ?: id
    def unzip = query.name.endsWith(".gz")

    """
    in=${query}
    if ${unzip}
    then
        gunzip -cdf ${query} > ${prefix}.fasta
        in=${prefix}.fasta
    fi

    blat \\
        ${args} \\
        ${subject} \\
        \$in \\
        ${prefix}.psl

    if ${unzip}
    then
        rm ${prefix}.fasta
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.psl
    """
}

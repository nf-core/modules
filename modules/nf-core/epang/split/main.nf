// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EPANG_SPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        refaln: Path,
        fullaln: Path,
        epang_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        query: file("*query.fasta.gz"),
        reference: file("*reference.fasta.gz"),
    )

    script:
    def args = epang_split_args ?: ''
    def prefix = output_prefix ?: id
    """
    epa-ng \\
        ${args} \\
        --split ${refaln} ${fullaln}

    gzip -c query.fasta > ${prefix}.query.fasta.gz; rm query.fasta
    gzip -c reference.fasta > ${prefix}.reference.fasta.gz; rm reference.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_query.fasta
    gzip ${prefix}_query.fasta
    touch ${prefix}_reference.fasta
    gzip ${prefix}_reference.fasta
    """
}

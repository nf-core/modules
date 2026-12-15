// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EAUTILS_FASTQSTATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        eautils_fastqstats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        general_stats: file("*_general.tsv"),
        per_base_stats: file("*_per_base.tsv"),
    )

    script:
    def args = eautils_fastqstats_args ?: ''
    def prefix = output_prefix ?: id
    """
    fastq-stats ${args} ${fastq} -x ${prefix}_per_base.tsv > ${prefix}_general.tsv
    """

    stub:
    def args = eautils_fastqstats_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_general.tsv
    touch ${prefix}_per_base.tsv
    """
}

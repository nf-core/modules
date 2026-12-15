// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_STATS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seqkit_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.tsv"),
    )

    script:
    def args = seqkit_stats_args ?: '--all'
    def prefix = output_prefix ?: id
    """
    seqkit stats \\
        --tabular \\
        --threads ${task.cpus} \\
        ${args} \\
        ${reads.join(' ')} > '${prefix}.tsv'
    """

    stub:
    def args = seqkit_stats_args ?: '--all'
    def prefix = output_prefix ?: id
    """
    echo ${args}

    printf 'file\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len\\n' > '${prefix}.tsv'
    for f in ${reads.join(' ')}; do
        printf '%s\\tFASTQ\\tDNA\\t1\\t100\\t100\\t100\\t100\\n' "\$f" >> '${prefix}.tsv'
    done
    """
}

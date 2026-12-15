// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MGNIFAM_GENERATEFAMILIES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        clustering: Path,
        fasta_file: Path,
        fasta_index: Path?,
        mgnifam_generatefamilies_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        seed_msa: files("${prefix}/seed_msa/*.sto.gz", optional: true),
        full_msa: files("${prefix}/full_msa/*.sto.gz", optional: true),
        hmm: files("${prefix}/hmm/*.hmm.gz", optional: true),
        rf: files("${prefix}/rf/*.txt", optional: true),
        tsv: file("${prefix}/${prefix}_families.tsv", optional: true),
        csv: file("${prefix}/${prefix}_metadata.csv", optional: true),
        log: file("${prefix}/${prefix}.log", optional: true),
        reps_fasta: file("${prefix}/${prefix}_reps.fasta.gz", optional: true),
        successful: file("${prefix}/${prefix}_successful.txt", optional: true),
        discarded: file("${prefix}/${prefix}_discarded.csv", optional: true),
        converged: file("${prefix}/${prefix}_converged.txt", optional: true),
        stats: file("${prefix}/${prefix}_mgnifam_stats.json", optional: true),
    )

    script:
    def args = mgnifam_generatefamilies_args ?: ''
    prefix = output_prefix ?: id
    def index = fasta_index ? "--fasta_index \"${fasta_index}\"" : ''
    """
    mgnifam generate_families \\
        --clusters_chunk "${clustering}" \\
        --fasta_file "${fasta_file}" \\
        --output_dir "${prefix}" \\
        --cpus ${task.cpus} \\
        --chunk_id "${prefix}" \\
        ${index} \\
        ${args}
    """

    stub:
    def args = mgnifam_generatefamilies_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}/seed_msa ${prefix}/full_msa ${prefix}/hmm ${prefix}/rf
    echo "" | gzip > ${prefix}/seed_msa/${prefix}_1.sto.gz
    echo "" | gzip > ${prefix}/full_msa/${prefix}_1.sto.gz
    echo "" | gzip > ${prefix}/hmm/${prefix}_1.hmm.gz
    touch ${prefix}/rf/${prefix}_1.txt
    touch ${prefix}/${prefix}_families.tsv
    touch ${prefix}/${prefix}_metadata.csv
    touch ${prefix}/${prefix}.log
    echo "" | gzip > ${prefix}/${prefix}_reps.fasta.gz
    touch ${prefix}/${prefix}_successful.txt
    touch ${prefix}/${prefix}_discarded.csv
    touch ${prefix}/${prefix}_converged.txt
    touch ${prefix}/${prefix}_mgnifam_stats.json
    """
}

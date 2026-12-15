// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MGNIFAM_UPDATEFAMILIES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hmms: List<Path>,
        fasta_file: Path,
        fasta_index: Path?,
        mgnifam_updatefamilies_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs hmms, 'hmm_input/*'

    output:
    record(
        id: id,
        seed_msa: files("${prefix}/seed_msa/*.sto.gz", optional: true),
        full_msa: files("${prefix}/full_msa/*.sto.gz", optional: true),
        hmm: files("${prefix}/hmm/*.hmm.gz", optional: true),
        rf: files("${prefix}/rf/*.txt", optional: true),
        tsv: file("${prefix}/${prefix}_updated_families.tsv", optional: true),
        csv: file("${prefix}/${prefix}_updated_metadata.csv", optional: true),
        log: file("${prefix}/${prefix}_updated.log", optional: true),
        reps_fasta: file("${prefix}/${prefix}_updated_reps.fasta.gz", optional: true),
        successful: file("${prefix}/${prefix}_updated_successful.txt", optional: true),
        discarded: file("${prefix}/${prefix}_updated_discarded.csv", optional: true),
        converged: file("${prefix}/${prefix}_updated_converged.txt", optional: true),
        delta: file("${prefix}/${prefix}_updated_delta.csv", optional: true),
        stats: file("${prefix}/${prefix}_updated_mgnifam_stats.json", optional: true),
    )

    script:
    def args = mgnifam_updatefamilies_args ?: ''
    prefix = output_prefix ?: id
    def index = fasta_index ? "--fasta_index \"${fasta_index}\"" : ''
    """
    lib_file=\$(find hmm_input -maxdepth 1 -name '*.hmm.lib*' -print -quit)

    mgnifam update_families \\
        --hmm_input "\${lib_file:-hmm_input}" \\
        --fasta_file "${fasta_file}" \\
        --output_dir "${prefix}" \\
        --cpus ${task.cpus} \\
        --chunk_id "${prefix}" \\
        ${index} \\
        ${args}
    """

    stub:
    def args = mgnifam_updatefamilies_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}/seed_msa ${prefix}/full_msa ${prefix}/hmm ${prefix}/rf
    echo "" | gzip > ${prefix}/seed_msa/1_7.sto.gz
    echo "" | gzip > ${prefix}/full_msa/1_7.sto.gz
    echo "" | gzip > ${prefix}/hmm/1_7.hmm.gz
    touch ${prefix}/rf/1_7.txt
    touch ${prefix}/${prefix}_updated_families.tsv
    touch ${prefix}/${prefix}_updated_metadata.csv
    touch ${prefix}/${prefix}_updated.log
    echo "" | gzip > ${prefix}/${prefix}_updated_reps.fasta.gz
    touch ${prefix}/${prefix}_updated_successful.txt
    touch ${prefix}/${prefix}_updated_discarded.csv
    touch ${prefix}/${prefix}_updated_converged.txt
    touch ${prefix}/${prefix}_updated_delta.csv
    touch ${prefix}/${prefix}_updated_mgnifam_stats.json
    """
}

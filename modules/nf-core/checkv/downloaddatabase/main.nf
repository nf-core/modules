// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHECKV_DOWNLOADDATABASE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        checkv_downloaddatabase_args: String?
    )

    output:
    record(
        checkv_db: files("${prefix}/*")
    )

    script:
    def args = checkv_downloaddatabase_args ?: ''
    prefix = "checkv_db"

    """
    checkv download_database \\
        ${args} \\
        ./${prefix}/
    """

    stub:
    prefix = "checkv_db"

    """
    mkdir ${prefix}
    touch ${prefix}/README.txt
    mkdir ${prefix}/genome_db
    touch ${prefix}/genome_db/changelog.tsv
    touch ${prefix}/genome_db/checkv_error.tsv
    touch ${prefix}/genome_db/checkv_info.tsv
    touch ${prefix}/genome_db/checkv_reps.faa
    touch ${prefix}/genome_db/checkv_reps.fna
    touch ${prefix}/genome_db/checkv_reps.tsv
    mkdir ${prefix}/hmm_db
    touch ${prefix}/hmm_db/checkv_hmms.tsv
    touch ${prefix}/hmm_db/genome_lengths.tsv
    """
}

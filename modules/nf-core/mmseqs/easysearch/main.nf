// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_EASYSEARCH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db_target: Path,
        mmseqs_easysearch_args: String?,
        find_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
    )

    script:
    def args = mmseqs_easysearch_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    # Extract files with specified args based suffix | remove suffix | isolate longest common substring of files
    DB_TARGET_PATH_NAME=\$(find -L "${db_target}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sed -e 'N;s/^\\(.*\\).*\\n\\1.*\$/\\1\\n\\1/;D' )

    mmseqs \\
        easy-search \\
        ${fasta} \\
        \$DB_TARGET_PATH_NAME \\
        ${prefix}.tsv \\
        tmp1 \\
        ${args} \\
        --threads ${task.cpus}


    """

    stub:
    def args = mmseqs_easysearch_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    prefix = output_prefix ?: id
    """
    echo ${args}
    echo ${args2}
    touch ${prefix}.tsv

    """
}

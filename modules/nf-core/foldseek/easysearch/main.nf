// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDSEEK_EASYSEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        db: Path,
        db_id: String,
        foldseek_easysearch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aln: file("${prefix}.m8"),
    )

    script:
    def args = foldseek_easysearch_args ?: ''
    prefix = output_prefix ?: id
    """
    DB_NAME="${db}/${db_id}"
    if [ ! -f "\${DB_NAME}.dbtype" ]; then
        DB_NAME=\$(find -L "${db}/" -maxdepth 1 -name '*.lookup' | sed 's/\\.lookup\$//')
        if [ "\$(printf '%s\\n' "\$DB_NAME" | grep -c .)" -ne 1 ]; then
            echo "ERROR: ${db}/${db_id} not found and expected exactly one .lookup file in ${db}" >&2
            exit 1
        fi
    fi

    foldseek \\
        easy-search \\
        ${pdb} \\
        "\$DB_NAME" \\
        ${prefix}.m8 \\
        tmp \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.m8
    """
}

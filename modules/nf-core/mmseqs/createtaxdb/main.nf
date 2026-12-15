// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MMSEQS_CREATETAXDB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db: Path,
        taxdump_dir: Path?,
        tax_mapping_file: Path?,
        mmseqs_createtaxdb_args: String?,
        find_args: String?
    )

    output:
    record(
        id: id,
        db_with_taxonomy: file(db.name, type: 'dir'),
    )

    script:
    def args = mmseqs_createtaxdb_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    taxdump_opt = taxdump_dir ? "--ncbi-tax-dump ${taxdump_dir}" : ""
    tax_mapping_opt = taxdump_dir && tax_mapping_file ? "--tax-mapping-file ${tax_mapping_file}" : ""
    """
    # Find database files, remove extension, and sort to get base name first (e.g., 'mmseqs' before 'mmseqs_aln')
    DB_INPUT_PATH_NAME=\$(find -L "${db}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sort | head -1)

    mmseqs createtaxdb \\
      \${DB_INPUT_PATH_NAME} \\
      ./tmp \\
      --threads ${task.cpus} \\
      ${taxdump_opt} \\
      ${tax_mapping_opt} \\
      ${args}
    """

    stub:
    def args = mmseqs_createtaxdb_args ?: ''
    def args2 = find_args ?: "*.dbtype"
    """
    # Find database files, remove extension, and sort to get base name first (e.g., 'mmseqs' before 'mmseqs_aln')
    DB_INPUT_PATH_NAME=\$(find -L "${db}/" -maxdepth 1 -name "${args2}" | sed 's/\\.[^.]*\$//' | sort | head -1)

    echo ${args}
    touch "${db}/\$(basename \${DB_INPUT_PATH_NAME})_mapping"
    touch "${db}/\$(basename \${DB_INPUT_PATH_NAME})_taxonomy"
    """
}

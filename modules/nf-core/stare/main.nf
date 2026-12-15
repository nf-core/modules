// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STARE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed_file: Path?,
        contact_folder: Path?,
        existing_abc: Path?,
        annotation: Path,
        genome: Path,
        psem: Path,
        exclude_bed: Path?,
        genes: Path?,
        stare_args: String?
    )

    output:
    record(
        id: id,
        affinities: file("${id}/Gene_TF_matrices/${id}_TF_Gene_Affinities.txt"),
    )

    script:
    def args = stare_args ?: ''

    def path_bed_file = bed_file ? "-b ${bed_file}" : ""
    def path_contact_folder = contact_folder ? "-f ${contact_folder}" : ""
    def path_existing_abc = existing_abc ? "-r ${existing_abc}" : ""
    def path_exclude_bed = exclude_bed ? "-x ${exclude_bed}" : ""
    def path_genes = genes ? "-u ${genes}" : ""

    """
    STARE.sh \\
        ${args} \\
        -a ${annotation} \\
        -g ${genome} \\
        -p ${psem} \\
        -o ${id} \\
        -c ${task.cpus} \\
        ${path_bed_file} \\
        ${path_exclude_bed} \\
        ${path_genes} \\
        ${path_contact_folder} \\
        ${path_existing_abc}

    gunzip -f ${id}/Gene_TF_matrices/${id}_TF_Gene_Affinities.txt.gz
    """

    stub:
    """
    mkdir -p ${id}/Gene_TF_matrices
    touch ${id}/Gene_TF_matrices/${id}_TF_Gene_Affinities.txt
    """
}

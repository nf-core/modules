// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLOBTK_SNAIL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        full_table: Path?,
        blob_dir: Path?,
        format: String,
        blobtk_snail_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        images: file("*.{svg,png}", optional: true),
        descriptions: file("*.{json,yaml}", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def args = blobtk_snail_args ?: ""
    def blob_dir_args = blob_dir ? "--blobdir ${blob_dir}" : ""
    def full_table_args = full_table ? "--busco ${full_table}" : ""
    def output_image = "${prefix}_snail.${format}"

    """
    blobtk snail \\
        --fasta ${fasta} \\
        ${blob_dir_args} \\
        ${full_table_args} \\
        ${args} \\
        --output ${output_image}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.svg
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRDEEP2_MIRDEEP2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        processed_reads: Path,
        genome_mappings: Path,
        fasta: Path,
        mature: Path?,
        hairpin: Path?,
        mature_other_species: Path?,
        mirdeep2_mirdeep2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outputs: files("result*.*"),
        pdfs: file("pdfs_*", optional: true),
    )

    script:
    def args = mirdeep2_mirdeep2_args ?: ''
    def prefix = output_prefix ?: id
    def mature_species = mature ? "${mature}" : "none"
    def mature_other = mature_other_species ? "${mature_other_species}" : "none"
    def precursors = hairpin ? "${hairpin}" : "none"

    """
    miRDeep2.pl \\
        ${processed_reads} \\
        ${fasta} \\
        ${genome_mappings} \\
        ${mature_species} \\
        ${mature_other} \\
        ${precursors} \\
        ${args}

    mv result_*.bed result_${prefix}.bed
    mv result_*.csv result_${prefix}.csv
    mv result_*.html result_${prefix}.html

    # Give the per-miRNA structure PDFs (not created with -d) a stable name and point the HTML report links to it
    for pdf_dir in pdfs_*; do
        if [ -d "\$pdf_dir" ] && [ "\$pdf_dir" != "pdfs_${prefix}" ]; then
            mv "\$pdf_dir" pdfs_${prefix}
            sed -i 's#href="pdfs_[^/"]*/#href="pdfs_${prefix}/#g' result_${prefix}.html
        fi
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch result_${prefix}.html
    touch result_${prefix}.bed
    touch result_${prefix}.csv
    mkdir pdfs_${prefix}
    touch pdfs_${prefix}/${prefix}.pdf
    """
}

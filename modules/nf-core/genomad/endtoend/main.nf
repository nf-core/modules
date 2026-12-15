// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENOMAD_ENDTOEND {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        genomad_db: Path,
        genomad_endtoend_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genomad_results: file(prefix, type: 'dir'),
        aggregated_classification: file("${prefix}/*_aggregated_classification/*_aggregated_classification.tsv", optional: true),
        marker_classification: file("${prefix}/*_marker_classification/*_marker_classification.tsv", optional: true),
        taxonomy: file("${prefix}/*_annotate/*_taxonomy.tsv"),
        provirus: file("${prefix}/*_find_proviruses/*_provirus.tsv"),
        compositions: file("${prefix}/*_score_calibration/*_compositions.tsv", optional: true),
        calibrated_classification: file("${prefix}/*_score_calibration/*_calibrated_aggregated_classification.tsv", optional: true),
        plasmid_fasta: file("${prefix}/*_summary/*_plasmid.fna.gz"),
        plasmid_genes: file("${prefix}/*_summary/*_plasmid_genes.tsv"),
        plasmid_proteins: file("${prefix}/*_summary/*_plasmid_proteins.faa.gz"),
        plasmid_summary: file("${prefix}/*_summary/*_plasmid_summary.tsv"),
        virus_fasta: file("${prefix}/*_summary/*_virus.fna.gz"),
        virus_genes: file("${prefix}/*_summary/*_virus_genes.tsv"),
        virus_proteins: file("${prefix}/*_summary/*_virus_proteins.faa.gz"),
        virus_summary: file("${prefix}/*_summary/*_virus_summary.tsv"),
    )

    script:
    def args = genomad_endtoend_args ?: ''
    prefix = output_prefix ?: id
    """
    genomad \\
        end-to-end \\
        ${fasta} \\
        ${prefix}/ \\
        ${genomad_db} \\
        --threads ${task.cpus} \\
        ${args}

    gzip ${prefix}/**/*.fna
    gzip ${prefix}/**/*.faa
    """

    stub:
    def args = genomad_endtoend_args ?: ''
    def filename = fasta.baseName
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}
    mkdir ${prefix}/${filename}_aggregated_classification
    touch ${prefix}/${filename}_aggregated_classification/${filename}_aggregated_classification.tsv
    mkdir ${prefix}/${filename}_annotate
    touch ${prefix}/${filename}_annotate/${filename}_taxonomy.tsv
    mkdir ${prefix}/${filename}_find_proviruses
    touch ${prefix}/${filename}_find_proviruses/${filename}_provirus.tsv
    mkdir ${prefix}/${filename}_marker_classification
    touch ${prefix}/${filename}_marker_classification/${filename}_marker_classification.tsv
    mkdir ${prefix}/${filename}_nn_classification
    mkdir ${prefix}/${filename}_score_calibration
    touch ${prefix}/${filename}_score_calibration/${filename}_calibrated_aggregated_classification.tsv
    touch ${prefix}/${filename}_score_calibration/${filename}_compositions.tsv
    mkdir ${prefix}/${filename}_summary
    echo "" | gzip > ${prefix}/${filename}_summary/${filename}_plasmid.fna.gz
    touch ${prefix}/${filename}_summary/${filename}_plasmid_genes.tsv
    echo "" | gzip > ${prefix}/${filename}_summary/${filename}_plasmid_proteins.faa.gz
    touch ${prefix}/${filename}_summary/${filename}_plasmid_summary.tsv
    echo "" | gzip > ${prefix}/${filename}_summary/${filename}_virus.fna.gz
    touch ${prefix}/${filename}_summary/${filename}_virus_genes.tsv
    echo "" | gzip > ${prefix}/${filename}_summary/${filename}_virus_proteins.faa.gz
    touch ${prefix}/${filename}_summary/${filename}_virus_summary.tsv
    """
}

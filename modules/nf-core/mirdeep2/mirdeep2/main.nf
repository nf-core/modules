// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MIRDEEP2_MIRDEEP2 {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mirdeep2:2.0.1.3--hdfd78af_2':
        'quay.io/biocontainers/mirdeep2:2.0.1.3--hdfd78af_2' }"

    input:
    tuple val(meta), path(processed_reads), path(genome_mappings)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(mature), path(hairpin), path(mature_other_species)

    output:
    tuple val(meta), path("result*.{bed,csv,html}")    , emit: outputs
    tuple val(meta), path("pdfs_*")                    , emit: pdfs, optional: true
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('mirdeep2'), val("2.0.1.3"), emit: versions_mirdeep2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mature_species  = mature                ? "${mature}"              : "none"
    def mature_other    = mature_other_species  ? "${mature_other_species}": "none"
    def precursors      = hairpin               ? "${hairpin}"             : "none"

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
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch result_${prefix}.html
    touch result_${prefix}.bed
    touch result_${prefix}.csv
    mkdir pdfs_${prefix}
    touch pdfs_${prefix}/${prefix}.pdf
    """
}

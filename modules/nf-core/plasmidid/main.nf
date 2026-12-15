// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLASMIDID {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        scaffold: Path,
        fasta: Path,
        plasmidid_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("${prefix}/*final_results.html"),
        tab: file("${prefix}/*final_results.tab"),
        images: file("${prefix}/images/", type: 'dir'),
        logs: file("${prefix}/logs/", type: 'dir'),
        data: file("${prefix}/data/", type: 'dir'),
        database: file("${prefix}/database/", type: 'dir'),
        fasta_files: file("${prefix}/fasta_files/", type: 'dir'),
        kmer: file("${prefix}/kmer/", type: 'dir'),
    )

    script:
    def args = plasmidid_args ?: ''
    prefix = output_prefix ?: id
    """
    plasmidID \\
        -d ${fasta} \\
        -s ${prefix} \\
        -c ${scaffold} \\
        ${args} \\
        -o .

    mv NO_GROUP/${prefix} ./${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/images ${prefix}/logs ${prefix}/data ${prefix}/database ${prefix}/fasta_files ${prefix}/kmer
    touch ${prefix}/${prefix}_final_results.html
    touch ${prefix}/${prefix}_final_results.tab
    touch ${prefix}/images/${prefix}_convergence.png
    touch ${prefix}/logs/plasmidID.log
    touch ${prefix}/data/${prefix}.bed
    touch ${prefix}/database/${prefix}_database.fasta
    touch ${prefix}/fasta_files/${prefix}_convergence.fasta
    touch ${prefix}/kmer/${prefix}_kmer.txt
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COMPLEASM_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        library_path: Path?,
        lineage: String,
        compleasm_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file("*/summary.txt"),
        full_table: file("*/*/full_table.tsv"),
        full_table_busco_format: file("*/*/full_table_busco_format.tsv"),
        gff: file("*/*/detected_genes.gff"),
        gene_marker: file("*/*/gene_marker.fasta"),
        translated_protein: file("*/*/translated_protein.fasta"),
        library: file("mb_downloads", type: 'dir', optional: true),
    )

    script:
    def args = compleasm_run_args ?: ''
    def prefix = output_prefix ?: "${id}-${lineage}"
    def compleasm_lineage = lineage == 'auto' ? '--autolineage' : "--lineage ${lineage}"
    def compleasm_library = library_path ? "-L ${library_path}" : ''
    """
    compleasm run \\
        --threads ${task.cpus} \\
        --assembly_path ${fasta} \\
        --output_dir ${prefix} \\
        ${compleasm_lineage} \\
        ${compleasm_library} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}-${lineage}"
    """
    mkdir -p ${prefix}/${lineage}
    touch ${prefix}/summary.txt
    touch ${prefix}/${lineage}/full_table.tsv
    touch ${prefix}/${lineage}/full_table_busco_format.tsv
    touch ${prefix}/${lineage}/detected_genes.gff
    touch ${prefix}/${lineage}/gene_marker.fasta
    touch ${prefix}/${lineage}/translated_protein.fasta
    """
}

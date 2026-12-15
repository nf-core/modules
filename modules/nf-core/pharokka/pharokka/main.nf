// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PHAROKKA_PHAROKKA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        phage_fasta: Path,
        pharokka_db: Path,
        pharokka_pharokka_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cds_final_merged_output: file("${prefix}_pharokka/${prefix}_cds_final_merged_output.tsv"),
        cds_functions: file("${prefix}_pharokka/${prefix}_cds_functions.tsv"),
        length_gc_cds_density: file("${prefix}_pharokka/${prefix}_length_gc_cds_density.tsv"),
        card: file("${prefix}_pharokka/${prefix}_top_hits_card.tsv", optional: true),
        vfdb: file("${prefix}_pharokka/${prefix}_top_hits_vfdb.tsv", optional: true),
        mash: file("${prefix}_pharokka/${prefix}_top_hits_mash_inphared.tsv", optional: true),
        reoriented: file("${prefix}_pharokka/${prefix}_genome_terminase_reoriented.fasta", optional: true),
    )

    script:
    def args = pharokka_pharokka_args ?: ''
    prefix = output_prefix ?: id

    """
    pharokka.py \\
        --infile ${phage_fasta} \\
        --outdir ${prefix}_pharokka \\
        --database ${pharokka_db} \\
        --threads ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}_pharokka
    touch ${prefix}_pharokka/${prefix}.gbk
    touch ${prefix}_pharokka/${prefix}.log
    touch ${prefix}_pharokka/${prefix}_cds_final_merged_output.tsv
    touch ${prefix}_pharokka/${prefix}_cds_functions.tsv
    touch ${prefix}_pharokka/${prefix}_length_gc_cds_density.tsv
    touch ${prefix}_pharokka/${prefix}_top_hits_card.tsv
    touch ${prefix}_pharokka/${prefix}_top_hits_vfdb.tsv
    touch ${prefix}_pharokka/${prefix}_top_hits_mash_inphared.tsv
    touch ${prefix}_pharokka/${prefix}_genome_terminase_reoriented.fasta
    """
}

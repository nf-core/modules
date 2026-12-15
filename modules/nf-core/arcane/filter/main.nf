// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARCANE_FILTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        arcane_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genes: file("*/*_genes.txt"),
        pickle: file("*/*_mapping_gene_ids.pickle"),
        csv: file("*/*_new_id_to_original.csv"),
        reference: file("*/*_ref.fa.gz"),
        extracted_genes: file("*/*_extracted_genes.fa.gz", optional: true),
    )

    script:
    def args = arcane_filter_args ?: ''
    def prefix = output_prefix ?: id
    """
    arcane filter \\
        --fasta ${fasta} \\
        --gtf ${gtf} \\
        --prefix ${prefix} \\
        --name ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    echo "" | gzip > ${prefix}/arcane_${prefix}_ref.fa.gz
    echo "" | gzip > ${prefix}/arcane_${prefix}_extracted_genes.fa.gz
    touch ${prefix}/arcane_${prefix}_genes.txt
    touch ${prefix}/arcane_${prefix}_new_id_to_original.csv
    touch ${prefix}/arcane_${prefix}_mapping_gene_ids.pickle
    """
}

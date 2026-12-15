// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATLASGENEANNOTATIONMANIPULATION_GTF2FEATUREANNOTATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        fasta: Path?,
        atlasgeneannotationmanipulation_gtf2featureannotation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        feature_annotation: file("*.anno.tsv"),
        filtered_cdna: file("*.fa.gz", optional: true),
    )

    script:
    def args = atlasgeneannotationmanipulation_gtf2featureannotation_args ?: ''
    def prefix = output_prefix ?: id
    def reference_cdna = fasta ? "--parse-cdnas ${fasta}" : ""

    """
    gtf2featureAnnotation.R \\
        --gtf-file ${gtf} \\
        --output-file ${prefix}.anno.tsv \\
        ${reference_cdna} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.anno.tsv
    """
}

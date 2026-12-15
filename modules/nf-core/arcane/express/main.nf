// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARCANE_EXPRESS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        hash: Path,
        info: Path,
        chemistry: String,
        arcane_express_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts: file("*_counts.mex.gz"),
        genes: file("*_genes.tsv.gz"),
        barcodes: file("*_barcodes.tsv.gz"),
    )

    script:
    def args = arcane_express_args ?: ''
    def prefix = output_prefix ?: id
    def index_base = hash.baseName
    """
    arcane express \\
        --index ${index_base} \\
        --R1 ${reads[0]} \\
        --R2 ${reads[1]} \\
        --chemistry ${chemistry} \\
        --out ${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_counts.mex.gz
    echo "" | gzip > ${prefix}_genes.tsv.gz
    echo "" | gzip > ${prefix}_barcodes.tsv.gz
    """
}

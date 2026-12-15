// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOUPORCELL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        barcodes: Path,
        fasta: Path,
        clusters: Integer,
        souporcell_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clusters: file("*/clusters.tsv"),
        vcf: file("*/cluster_genotypes.vcf"),
        ambient_rna: file("*/ambient_rna.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = souporcell_args ?: ""
    """
    mkdir -p temp
    export TMPDIR=./temp
    souporcell_pipeline.py \\
        -i ${bam} \\
        -b ${barcodes} \\
        -f ${fasta} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        -k ${clusters} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    touch ${prefix}/clusters.tsv
    touch ${prefix}/cluster_genotypes.vcf
    touch ${prefix}/ambient_rna.txt
    """
}

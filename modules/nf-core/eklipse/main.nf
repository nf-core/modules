// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EKLIPSE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        ref_gb: Path?,
        eklipse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        deletions: file("*deletions.csv"),
        genes: file("*genes.csv"),
        circos: file("*.png"),
    )

    script:
    def args = eklipse_args ?: ''
    def prefix = output_prefix ?: id
    def ref_gb_path = ref_gb ? "${ref_gb}" : "/usr/local/bin/data/NC_012920.1.gb"
    """
    echo "${bam}\t${prefix}" > infile.txt
    eKLIPse.py \\
        -in infile.txt \\
        -ref ${ref_gb_path} \\
        ${args}
    mv eKLIPse_*/eKLIPse_deletions.csv eKLIPse_${prefix}_deletions.csv
    mv eKLIPse_*/eKLIPse_genes.csv eKLIPse_${prefix}_genes.csv
    mv eKLIPse_*/eKLIPse_${prefix}.png eKLIPse_${prefix}.png
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch eKLIPse_${prefix}_deletions.csv
    touch eKLIPse_${prefix}_genes.csv
    touch eKLIPse_${prefix}.png
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLSNP_MODEA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        region_vcf: Path?,
        barcode: Path,
        cellsnp_modea_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        base: file('*.base.vcf.gz'),
        cell: file('*.cells.vcf.gz', optional: true),
        sample: file('*.samples.tsv'),
        allele_depth: file('*.tag.AD.mtx'),
        depth_coverage: file('*.tag.DP.mtx'),
        depth_other: file('*.tag.OTH.mtx'),
    )

    script:
    def args = cellsnp_modea_args ?: ''
    def prefix = output_prefix ?: id
    def region_file = region_vcf ? "-R ${region_vcf}" : ''
    """
    cellsnp-lite -s ${bam} \\
        -b ${barcode} \\
        ${region_file} \\
        -O . \\
        --gzip \\
        --nproc ${task.cpus} \\
        ${args}

    mv cellSNP.base.vcf.gz ${prefix}.base.vcf.gz
    if [[ "${args}" == *"--genotype"* ]]; then
        mv cellSNP.cells.vcf.gz ${prefix}.cells.vcf.gz
    fi
    mv cellSNP.tag.AD.mtx ${prefix}.tag.AD.mtx
    mv cellSNP.tag.DP.mtx ${prefix}.tag.DP.mtx
    mv cellSNP.tag.OTH.mtx ${prefix}.tag.OTH.mtx
    mv cellSNP.samples.tsv ${prefix}.samples.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    echo "" | gzip > ${prefix}.base.vcf.gz
    touch ${prefix}.samples.tsv
    touch ${prefix}.tag.AD.mtx
    touch ${prefix}.tag.DP.mtx
    touch ${prefix}.tag.OTH.mtx
    """
}

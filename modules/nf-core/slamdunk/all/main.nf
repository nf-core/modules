// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SLAMDUNK_ALL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        fasta: Path,
        bed: Path,
        filter_bed: Path?,
        slamdunk_all_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("outputs/map/*.bam"),
        filtered_bam: files("outputs/filter/*.bam"),
        filtered_bai: files("outputs/filter/*.bam.bai"),
        vcf: files("outputs/snp/*.vcf", optional: true),
        tsv: files("outputs/count/*.tsv"),
        plus_bedgraph: files("outputs/count/*_plus.bedgraph"),
        mins_bedgraph: files("outputs/count/*_mins.bedgraph"),
    )

    script:
    def args = slamdunk_all_args ?: ''
    def filterbed = filter_bed ? "-fb ${filter_bed}" : ""
    """
    slamdunk \\
        all \\
        -r ${fasta} \\
        -b ${bed} \\
        -t ${task.cpus} \\
        -o outputs \\
        ${args} \\
        ${filterbed} \\
        ${input.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p outputs/map
    mkdir -p outputs/filter
    mkdir -p outputs/snp
    mkdir -p outputs/count

    touch outputs/map/${prefix}.bam
    touch outputs/filter/${prefix}_filtered.bam
    touch outputs/filter/${prefix}_filtered.bam.bai
    touch outputs/snp/${prefix}.vcf
    touch outputs/count/${prefix}.tsv
    touch outputs/count/${prefix}_plus.bedgraph
    touch outputs/count/${prefix}_mins.bedgraph
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBCPGTOOLS_ALIGNEDBAMTOCPGSCORES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        pbcpgtools_alignedbamtocpgscores_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        combined_bed: file("*.combined.bed.gz"),
        combined_bed_index: file("*.combined.bed.gz.tbi"),
        combined_bigwig: file("*.combined.bw"),
        hap1_bed: file("*.hap1.bed.gz", optional: true),
        hap1_bed_index: file("*.hap1.bed.gz.tbi", optional: true),
        hap1_bigwig: file("*.hap1.bw", optional: true),
        hap2_bed: file("*.hap2.bed.gz", optional: true),
        hap2_bed_index: file("*.hap2.bed.gz.tbi", optional: true),
        hap2_bigwig: file("*.hap2.bw", optional: true),
    )

    script:
    def args = pbcpgtools_alignedbamtocpgscores_args ?: ''
    def prefix = output_prefix ?: id
    """
    aligned_bam_to_cpg_scores \\
        --bam ${bam} \\
        --output-prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.combined.bed.gz
    touch ${prefix}.combined.bed.gz.tbi
    touch ${prefix}.combined.bw

    echo "" | gzip > ${prefix}.hap1.bed.gz
    touch ${prefix}.hap1.bed.gz.tbi
    touch ${prefix}.hap1.bw

    echo "" | gzip > ${prefix}.hap2.bed.gz
    touch ${prefix}.hap2.bed.gz.tbi
    touch ${prefix}.hap2.bw
    """
}

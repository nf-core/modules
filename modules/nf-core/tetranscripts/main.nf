// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TETRANSCRIPTS {
    tag control_id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam_t: List<Path>,
        bam_c: List<Path>,
        g_gtf: Path,
        te_gtf: Path,
        control_id: String,
        tetranscripts_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        countTable: file("*.cntTable"),
        log2fc: file("*.R"),
        analysis: file("*_analysis.txt", optional: true),
        sigdiff: file("*_gene_TE.txt", optional: true),
    )

    script:
    def args = tetranscripts_args ?: ''
    def prefix = output_prefix ?: control_id
    // Join multiple BAM files with spaces for -t and -c arguments
    def treatment_bams = bam_t.join(' ')
    def control_bams = bam_c.join(' ')
    """
    TEtranscripts \\
	-t ${treatment_bams} \\
	-c ${control_bams} \\
	--GTF ${g_gtf} \\
	--TE ${te_gtf} \\
	--project ${prefix} \\
        ${args}

    """

    stub:
    def args = tetranscripts_args ?: ''
    def prefix = output_prefix ?: control_id
    """
    echo ${args}

    touch ${prefix}.R
    touch ${prefix}.cntTable
    touch ${prefix}_gene_TE_analysis.txt
    touch ${prefix}_sigdiff_gene_TE.txt

    """
}

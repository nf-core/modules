// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SITEDEPTHTOBAF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        site_depths: List<Path>,
        site_depths_indices: Set<Path>,
        vcf: Path,
        tbi: Path,
        fasta: Path?,
        fasta_fai: Path,
        dict: Path,
        gatk4_sitedepthtobaf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        baf: file("*.baf.txt.gz"),
        baf_tbi: file("*.baf.txt.gz.tbi")
    )

    script:
    def args = gatk4_sitedepthtobaf_args ?: ''
    def prefix = output_prefix ?: id

    def site_depth_input = site_depths.collect { site_depth -> "--site-depth ${site_depth}" }.join(" ")
    def reference = fasta ? "--reference ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SiteDepthtoBAF] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        SiteDepthtoBAF \\
        --baf-evidence-output ${prefix}.baf.txt.gz \\
        --baf-sites-vcf ${vcf} \\
        ${site_depth_input} \\
        ${reference} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.baf.txt.gz
    touch ${prefix}.baf.txt.gz.tbi
    """
}

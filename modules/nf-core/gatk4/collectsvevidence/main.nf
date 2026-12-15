// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_COLLECTSVEVIDENCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        site_depth_vcf: Path?,
        site_depth_vcf_tbi: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        dict: Path?,
        gatk4_collectsvevidence_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split_read_evidence: file("*.sr.txt.gz"),
        split_read_evidence_index: file("*.sr.txt.gz.tbi"),
        paired_end_evidence: file("*.pe.txt.gz"),
        paired_end_evidence_index: file("*.pe.txt.gz.tbi"),
        site_depths: file("*.sd.txt.gz", optional: true),
        site_depths_index: file("*.sd.txt.gz.tbi", optional: true)
    )

    script:
    def args = gatk4_collectsvevidence_args ?: ''
    def prefix = output_prefix ?: id

    def sd_vcf = site_depth_vcf ? "--sd-file ${prefix}.sd.txt.gz --site-depth-locs-vcf ${site_depth_vcf}" : ""
    def reference = fasta ? "--reference ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK COLLECTSVEVIDENCE] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CollectSVEvidence \\
        ${args} \\
        --input ${input} \\
        --sr-file ${prefix}.sr.txt.gz \\
        --pe-file ${prefix}.pe.txt.gz \\
        ${sd_vcf} \\
        ${reference} \\
        --tmp-dir . \\
    """

    stub:
    def prefix = output_prefix ?: id
    def sd_vcf = site_depth_vcf ? "echo '' | gzip > ${prefix}.sd.txt.gz" : ""
    def sd_vcf_tbi = site_depth_vcf_tbi ? "touch ${prefix}.sd.txt.gz.tbi" : ""
    """
    echo "" | gzip > ${prefix}.sr.txt.gz
    touch ${prefix}.sr.txt.gz.tbi
    echo "" | gzip > ${prefix}.pe.txt.gz
    touch ${prefix}.pe.txt.gz.tbi
    ${sd_vcf}
    ${sd_vcf_tbi}
    """
}

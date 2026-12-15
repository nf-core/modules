// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRELKA_GERMLINE {
    tag id
    label 'process_medium'
    label 'error_retry'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        target_bed: Path?,
        target_bed_index: Path?,
        fasta: Path,
        fai: Path,
        strelka_germline_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*variants.vcf.gz"),
        vcf_tbi: file("*variants.vcf.gz.tbi"),
        genome_vcf: file("*genome.vcf.gz"),
        genome_vcf_tbi: file("*genome.vcf.gz.tbi"),
    )

    script:
    def args = strelka_germline_args ?: ''
    def prefix = output_prefix ?: id
    def regions = target_bed ? "--callRegions ${target_bed}" : ""
    """
    configureStrelkaGermlineWorkflow.py \\
        --bam ${input} \\
        --referenceFasta ${fasta} \\
        ${regions} \\
        ${args} \\
        --runDir strelka

    sed -i s/"isEmail = isLocalSmtp()"/"isEmail = False"/g strelka/runWorkflow.py

    python strelka/runWorkflow.py -m local -j ${task.cpus}
    mv strelka/results/variants/genome.*.vcf.gz     ${prefix}.genome.vcf.gz
    mv strelka/results/variants/genome.*.vcf.gz.tbi ${prefix}.genome.vcf.gz.tbi
    mv strelka/results/variants/variants.vcf.gz     ${prefix}.variants.vcf.gz
    mv strelka/results/variants/variants.vcf.gz.tbi ${prefix}.variants.vcf.gz.tbi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.genome.vcf.gz
    touch ${prefix}.genome.vcf.gz.tbi
    echo "" | gzip > ${prefix}.variants.vcf.gz
    touch ${prefix}.variants.vcf.gz.tbi
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRELKA_SOMATIC {
    tag id
    label 'process_medium'
    label 'error_retry'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_normal: Path,
        input_index_normal: Path,
        input_tumor: Path,
        input_index_tumor: Path,
        manta_candidate_small_indels: Path?,
        manta_candidate_small_indels_tbi: Path?,
        target_bed: Path?,
        target_bed_index: Path?,
        fasta: Path,
        fai: Path,
        strelka_somatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf_indels: file("*.somatic_indels.vcf.gz"),
        vcf_indels_tbi: file("*.somatic_indels.vcf.gz.tbi"),
        vcf_snvs: file("*.somatic_snvs.vcf.gz"),
        vcf_snvs_tbi: file("*.somatic_snvs.vcf.gz.tbi"),
    )

    script:
    def args = strelka_somatic_args ?: ''
    def prefix = output_prefix ?: id
    def options_target_bed = target_bed ? "--callRegions ${target_bed}" : ""
    def options_manta = manta_candidate_small_indels ? "--indelCandidates ${manta_candidate_small_indels}" : ""
    """
    configureStrelkaSomaticWorkflow.py \\
        --tumor ${input_tumor} \\
        --normal ${input_normal} \\
        --referenceFasta ${fasta} \\
        ${options_target_bed} \\
        ${options_manta} \\
        ${args} \\
        --runDir strelka

    sed -i s/"isEmail = isLocalSmtp()"/"isEmail = False"/g strelka/runWorkflow.py

    python strelka/runWorkflow.py -m local -j ${task.cpus}
    mv strelka/results/variants/somatic.indels.vcf.gz     ${prefix}.somatic_indels.vcf.gz
    mv strelka/results/variants/somatic.indels.vcf.gz.tbi ${prefix}.somatic_indels.vcf.gz.tbi
    mv strelka/results/variants/somatic.snvs.vcf.gz       ${prefix}.somatic_snvs.vcf.gz
    mv strelka/results/variants/somatic.snvs.vcf.gz.tbi   ${prefix}.somatic_snvs.vcf.gz.tbi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.somatic_indels.vcf.gz
    touch ${prefix}.somatic_indels.vcf.gz.tbi
    echo "" | gzip > ${prefix}.somatic_snvs.vcf.gz
    touch ${prefix}.somatic_snvs.vcf.gz.tbi
    """
}

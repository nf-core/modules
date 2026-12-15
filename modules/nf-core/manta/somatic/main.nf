// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MANTA_SOMATIC {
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
        target_bed: Path?,
        target_bed_tbi: Path?,
        fasta: Path,
        fai: Path,
        config: Path?,
        manta_somatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        candidate_small_indels_vcf: file("*.candidate_small_indels.vcf.gz"),
        candidate_small_indels_vcf_tbi: file("*.candidate_small_indels.vcf.gz.tbi"),
        candidate_sv_vcf: file("*.candidate_sv.vcf.gz"),
        candidate_sv_vcf_tbi: file("*.candidate_sv.vcf.gz.tbi"),
        diploid_sv_vcf: file("*.diploid_sv.vcf.gz"),
        diploid_sv_vcf_tbi: file("*.diploid_sv.vcf.gz.tbi"),
        somatic_sv_vcf: file("*.somatic_sv.vcf.gz"),
        somatic_sv_vcf_tbi: file("*.somatic_sv.vcf.gz.tbi"),
    )

    script:
    def args = manta_somatic_args ?: ''
    def prefix = output_prefix ?: id
    def options_manta = target_bed ? "--callRegions ${target_bed}" : ""
    def config_option = config ? "--config ${config}" : ""
    """
    configManta.py \\
        --tumorBam ${input_tumor} \\
        --normalBam ${input_normal} \\
        --reference ${fasta} \\
        ${config_option} \\
        --runDir manta \\
        ${options_manta} \\
        ${args}

    python manta/runWorkflow.py -m local -j ${task.cpus}

    mv manta/results/variants/candidateSmallIndels.vcf.gz \\
        ${prefix}.candidate_small_indels.vcf.gz
    mv manta/results/variants/candidateSmallIndels.vcf.gz.tbi \\
        ${prefix}.candidate_small_indels.vcf.gz.tbi
    mv manta/results/variants/candidateSV.vcf.gz \\
        ${prefix}.candidate_sv.vcf.gz
    mv manta/results/variants/candidateSV.vcf.gz.tbi \\
        ${prefix}.candidate_sv.vcf.gz.tbi
    mv manta/results/variants/diploidSV.vcf.gz \\
        ${prefix}.diploid_sv.vcf.gz
    mv manta/results/variants/diploidSV.vcf.gz.tbi \\
        ${prefix}.diploid_sv.vcf.gz.tbi
    mv manta/results/variants/somaticSV.vcf.gz \\
        ${prefix}.somatic_sv.vcf.gz
    mv manta/results/variants/somaticSV.vcf.gz.tbi \\
        ${prefix}.somatic_sv.vcf.gz.tbi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.candidate_small_indels.vcf.gz
    touch ${prefix}.candidate_small_indels.vcf.gz.tbi
    echo "" | gzip > ${prefix}.candidate_sv.vcf.gz
    touch ${prefix}.candidate_sv.vcf.gz.tbi
    echo "" | gzip > ${prefix}.diploid_sv.vcf.gz
    touch ${prefix}.diploid_sv.vcf.gz.tbi
    echo "" | gzip > ${prefix}.somatic_sv.vcf.gz
    touch ${prefix}.somatic_sv.vcf.gz.tbi
    """
}

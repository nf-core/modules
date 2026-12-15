// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MANTA_TUMORONLY {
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
        target_bed_tbi: Path?,
        fasta: Path,
        fai: Path,
        config: Path?,
        manta_tumoronly_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        candidate_small_indels_vcf: file("*candidate_small_indels.vcf.gz"),
        candidate_small_indels_vcf_tbi: file("*candidate_small_indels.vcf.gz.tbi"),
        candidate_sv_vcf: file("*candidate_sv.vcf.gz"),
        candidate_sv_vcf_tbi: file("*candidate_sv.vcf.gz.tbi"),
        tumor_sv_vcf: file("*tumor_sv.vcf.gz"),
        tumor_sv_vcf_tbi: file("*tumor_sv.vcf.gz.tbi"),
    )

    script:
    def args = manta_tumoronly_args ?: ''
    def prefix = output_prefix ?: id
    def options_manta = target_bed ? "--callRegions ${target_bed}" : ""
    def config_option = config ? "--config ${config}" : ""
    """
    configManta.py \\
        --tumorBam ${input} \\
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
    mv manta/results/variants/tumorSV.vcf.gz \\
        ${prefix}.tumor_sv.vcf.gz
    mv manta/results/variants/tumorSV.vcf.gz.tbi \\
        ${prefix}.tumor_sv.vcf.gz.tbi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.candidate_small_indels.vcf.gz
    touch ${prefix}.candidate_small_indels.vcf.gz.tbi
    echo "" | gzip > ${prefix}.candidate_sv.vcf.gz
    touch ${prefix}.candidate_sv.vcf.gz.tbi
    echo "" | gzip > ${prefix}.tumor_sv.vcf.gz
    touch ${prefix}.tumor_sv.vcf.gz.tbi
    """
}

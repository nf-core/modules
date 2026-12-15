// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LONGPHASE_PHASE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        snvs: Path,
        svs: Path?,
        mods: Path?,
        fasta: Path,
        fai: Path,
        longphase_phase_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        snv_vcf: file("${prefix}.vcf.gz"),
        sv_vcf: file("${prefix}_SV.vcf.gz", optional: true),
        mod_vcf: file("${prefix}_mod.vcf.gz", optional: true),
    )

    script:
    def args = longphase_phase_args ?: ''
    def args2 = bgzip_args ?: ''
    prefix = output_prefix ?: id
    def sv_file = svs ? "--sv-file ${svs}" : ""
    def mod_file = mods ? "--mod-file ${mods}" : ""
    def bams = bam.collectMany { file -> ["-b", "${file}"] }.join(" ")
    """
    longphase \\
        phase \\
        ${args} \\
        --threads ${task.cpus} \\
        -o ${prefix} \\
        --reference ${fasta} \\
        --snp-file ${snvs} \\
        ${bams} \\
        ${sv_file} \\
        ${mod_file}

    bgzip \\
        --threads ${task.cpus} \\
        ${args2} \\
        ${prefix}*.vcf
    """

    stub:
    def args = longphase_phase_args ?: ''
    prefix = output_prefix ?: id
    def sv_command = svs ? "echo '' | gzip > ${prefix}_SV.vcf.gz" : ""
    def mod_command = mods ? "echo '' | gzip > ${prefix}_mod.vcf.gz" : ""
    """
    echo ${args}
    echo "" | gzip > ${prefix}.vcf.gz

    ${sv_command}
    ${mod_command}
    """
}

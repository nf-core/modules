// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_PILEUP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        normal_bams: List<Path>,
        normal_bais: Set<Path>,
        tumor_bam: Path?,
        tumor_bai: Path?,
        fasta: Path,
        index: Path,
        biscuit_pileup_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = biscuit_pileup_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    def biscuit_cpus_floor = (task.cpus * 9).intdiv(10)
    def biscuit_cpus = biscuit_cpus_floor > 1 ? biscuit_cpus_floor : 1
    def bgzip_cpus = (task.cpus - biscuit_cpus < 1) ? biscuit_cpus : (task.cpus - biscuit_cpus)
    if (tumor_bam && normal_bams.size() > 1) {
        error("[BISCUIT_PILEUP] error: Tumor BAM provided with more than one normal BAM")
    }
    def input_files = (!tumor_bam) ? normal_bams.join(' ') : "-S -T ${tumor_bam} -I ${normal_bams.join(' ')}"
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit pileup \\
        -@ ${biscuit_cpus} \\
        ${args} \\
        ${index}/${fasta} \\
        ${input_files} \\
        | bgzip -@ ${bgzip_cpus} ${args2} > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo | gzip > ${prefix}.vcf.gz
    """
}

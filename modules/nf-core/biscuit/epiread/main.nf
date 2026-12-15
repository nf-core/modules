// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_EPIREAD {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        snp_bed: Path?,
        fasta: Path,
        index: Path,
        biscuit_epiread_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz"),
    )

    script:
    def args = biscuit_epiread_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    def biscuit_cpus_floor = (task.cpus * 9).intdiv(10)
    def biscuit_cpus = biscuit_cpus_floor > 1 ? biscuit_cpus_floor : 1
    def samtools_cpus = (task.cpus - biscuit_cpus < 1) ? biscuit_cpus : (task.cpus - biscuit_cpus)
    // As of 2/25/22, epiread does not support reading a gzipped SNP BED file.
    // This is a bit hacky but allows the user to supply a gzipped OR uncompressed bed file
    def unzip_snp_bed = snp_bed && snp_bed.name.endsWith('.gz') ? "bgzip -d ${snp_bed}" : ""
    def unzipped_snp_bed = snp_bed ? snp_bed.name.replaceFirst(/\.gz$/, '') : ""
    // SNP BED input is optional
    def options_snp_bed = snp_bed ? "-B ${unzipped_snp_bed}" : ""
    if (options_snp_bed == "${prefix}.bed.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    ${unzip_snp_bed}

    biscuit epiread \\
        -@ ${biscuit_cpus} \\
        ${args} \\
        ${options_snp_bed} \\
        ${index}/${fasta} \\
        ${bam} \\
        | LC_ALL=C sort -k1,1 -k2,2n \\
        | bgzip -@ ${samtools_cpus} \\
        ${args2} \\
        -c > ${prefix}.bed.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo | gzip > ${prefix}.bed.gz
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

/*
unfortunately need to output the version manually
because platypus CallVariants does not include --version or -v commend
 */
process PLATYPUS {
    tag id
    label 'process_medium'

    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor_file: Path,
        tumor_file_bai: Path,
        control_file: Path?,
        control_file_bai: Path?,
        fasta: Path,
        fai: Path,
        skipregions_file: Path?,
        platypus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file('*.vcf.gz'),
        tbi: file('*.vcf.gz.tbi'),
        log: file('*.log'),
    )

    script:
    def args = platypus_args ?: ''
    def prefix = output_prefix ?: id
    def bamlist = control_file ? "${control_file},${tumor_file}" : "${tumor_file}"
    def skipregions = skipregions_file ? "skipRegionsFile=${skipregions_file}" : ""

    """
    platypus callVariants \\
        --nCPU=${task.cpus}\\
        --bamFiles=${bamlist} \\
        --output=${prefix}.vcf \\
        --refFile=${fasta} \\
        --logFileName=${prefix}.log \\
        ${skipregions} \\
        ${args}

    bgzip --threads ${task.cpus} -c ${prefix}.vcf > ${prefix}.vcf.gz
    tabix ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.log
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}

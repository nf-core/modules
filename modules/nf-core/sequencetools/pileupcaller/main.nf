// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQUENCETOOLS_PILEUPCALLER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mpileup: Path,
        snpfile: Path,
        sample_names_fn: Path?,
        sequencetools_pileupcaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        eigenstrat: tuple(file("*.geno", optional: true), file("*.snp", optional: true), file("*.ind", optional: true)),
        plink: tuple(file("*.bed", optional: true), file("*.bim", optional: true), file("*.fam", optional: true)),
        freqsum: file("*.freqsum.gz", optional: true),
    )

    script:
    def args = sequencetools_pileupcaller_args ?: ''
    def prefix = output_prefix ?: id
    def sample_names = sample_names_fn ? "--sampleNameFile ${sample_names_fn}" : ''
    def args_list = args.tokenize()
    // If no output format is set, freqsum is produced in stdout.
    freqsum_output = "-e" in args_list || "--eigenstratOut" in args_list || "-p" in args_list || "--plinkOut" in args_list ? '' : "| gzip -c > ${prefix}.freqsum.gz"

    """
    gzip -cdf ${mpileup} | \\
    pileupCaller \\
        -f ${snpfile} \\
        ${sample_names} \\
        ${args} \\
        ${freqsum_output}
    """

    stub:
    def args = sequencetools_pileupcaller_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()
    // If no output format is set, freqsum is produced in stdout.
    freqsum_output = "-e" in args_list || "--eigenstratOut" in args_list || "-p" in args_list || "--plinkOut" in args_list ? '' : "echo | gzip > ${prefix}.freqsum.gz"
    plink_output = "-p" in args_list || "--plinkOut" in args_list ? "touch ${prefix}.{bed,bin,fam}" : ''
    eigenstrat_output = "-e" in args_list || "--eigenstratOut" in args_list ? "touch ${prefix}.{geno,snp,ind}" : ''
    """
    ${freqsum_output}
    ${plink_output}
    ${eigenstrat_output}
    """
}

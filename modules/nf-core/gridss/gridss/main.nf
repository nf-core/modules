// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_GRIDSS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputs: List<Path>,
        fasta: Path,
        fasta_fai: Path,
        bwa_index: Path?,
        gridss_gridss_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = gridss_gridss_args ?: ''
    def prefix = output_prefix ?: id
    def bwa = bwa_index ? "cp -s ${bwa_index}/* ." : ""
    """
    ${bwa}

    gridss \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        --jvmheap ${task.memory.toGiga() - 1}g \\
        --otherjvmheap ${task.memory.toGiga() - 1}g \\
        ${args} \\
        ${inputs.join(' ')}
    """

    stub:
    def args = gridss_gridss_args ?: ''
    def prefix = output_prefix ?: id
    def steps = args.contains("-s ")
        ? args.replaceFirst(/^.*-s /, '').replaceFirst(/ .*$/, '')
        : args.contains("--steps ")
            ? args.replaceFirst(/^.*--steps /, '').replaceFirst(/ .*$/, '')
            : "all"
    def vcf = steps.contains("call") || steps.contains("all") ? "echo '' | gzip > ${prefix}.vcf.gz" : ""
    """
    ${vcf}
    """
}

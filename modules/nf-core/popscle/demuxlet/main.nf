// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process POPSCLE_DEMUXLET {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path?,
        donor_genotype: Path,
        plp_prefix: String?,
        popscle_demuxlet_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        demuxlet_result: file('*.best'),
    )

    script:
    def args = popscle_demuxlet_args ?: ''
    def prefix = output_prefix ?: id
    def input = plp_prefix ? "--plp ${plp_prefix}" : "--sam ${bam}"

    """
    popscle demuxlet \\
        ${input}  \\
        --vcf ${donor_genotype} \\
        --out ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.best
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMOD_COMPOUND {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_vcf: Path,
        genmod_compound_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_compound.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    genmod \\
        compound \\
        ${genmod_compound_args ?: ''} \\
        --processes ${task.cpus} \\
        --outfile ${prefix}_compound.vcf \\
        ${input_vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_compound.vcf
    """
}

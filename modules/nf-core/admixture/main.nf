// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ADMIXTURE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed_ped_geno: Path,
        bim_map: Path,
        fam: Path,
        K: String,
        admixture_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ancestry_fractions: file("*.Q"),
        allele_frequencies: file("*.P"),
    )

    script:
    """
    admixture \\
        ${bed_ped_geno} \\
        ${K} \\
        -j${task.cpus} \\
        ${admixture_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.Q"
    touch "${prefix}.P"
    """
}

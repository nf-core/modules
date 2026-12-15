// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_MAKEPGEN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        plink2_makepgen_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pgen: file("*.pgen"),
        pvar: file("*.pvar"),
        psam: file("*.psam"),
    )

    script:
    def args = plink2_makepgen_args ?: ''
    def prefix = output_prefix ?: id
    def mem_mb = task.memory.toMega()
    """
    plink2 \\
        --bed ${bed} \\
        --bim ${bim} \\
        --fam ${fam} \\
        --make-pgen \\
        --memory ${mem_mb} \\
        --threads ${task.cpus} \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pgen
    touch ${prefix}.pvar
    touch ${prefix}.psam
    """
}

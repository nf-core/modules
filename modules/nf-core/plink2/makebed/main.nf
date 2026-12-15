// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_MAKEBED {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pgen: Path,
        psam: Path,
        pvar: Path,
        plink2_makebed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: tuple(file("*.bed"), file("*.bim"), file("*.fam")),
        log: file("*.log"),
    )

    script:
    def args = plink2_makebed_args ?: ''
    def prefix = output_prefix ?: id
    def mem_mb = task.memory.toMega()
    """
    plink2 \\
        --pgen ${pgen} \\
        --pvar ${pvar} \\
        --psam ${psam} \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        ${args} \\
        --make-bed \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    touch ${prefix}.bim
    touch ${prefix}.fam
    touch ${prefix}.log
    """
}

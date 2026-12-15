// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_EXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pgen: Path,
        psam: Path,
        pvar: Path,
        variants: Path,
        plink2_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        extract_pgen: file("*.pgen"),
        extract_psam: file("*.psam"),
        extract_pvar: file("*.pvar.zst"),
    )

    script:
    def args = plink2_extract_args ?: ''
    def prefix = output_prefix ?: id
    if ("${pgen}" == "${prefix}.pgen") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def mem_mb = task.memory.toMega()
    """
    plink2 \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        --pfile ${pgen.baseName} \\
        ${args} \\
        --extract ${variants} \\
        --make-pgen vzs \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pgen
    touch ${prefix}.psam
    touch ${prefix}.pvar.zst
    """
}

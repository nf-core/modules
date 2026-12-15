// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PINDEL_PINDEL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        bed: Path,
        pindel_pindel_args: String?,
        pindel_pindel_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bp: file("*_BP"),
        cem: file("*_CloseEndMapped"),
        del: file("*_D"),
        dd: file("*_DD", optional: true),
        int_final: file("*_INT_final"),
        inv: file("*_INV"),
        li: file("*_LI"),
        rp: file("*_RP"),
        si: file("*_SI"),
        td: file("*_TD"),
    )

    script:
    def args = pindel_pindel_args ?: ''
    def args2 = pindel_pindel_args2 ?: '500'
    def prefix = output_prefix ?: id

    """
    echo -e "${bam}\t${args2}\t${prefix}" > pindel.cfg

    pindel \\
        ${args} \\
        -T ${task.cpus} \\
        -o ${prefix} \\
        -f ${fasta} \\
        -j ${bed} \\
        -i pindel.cfg
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_{BP,CloseEndMapped,D,INT_final,INV,LI,RP,SI,TD}
    """
}

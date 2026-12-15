// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_LD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path?,
        bim: Path?,
        fam: Path?,
        vcf: Path?,
        bcf: Path?,
        snpfile: Path,
        plink_ld_args: String?,
        plink_ld_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ld: file("*.ld"),
        log: file("*.log"),
        nosex: file("*.nosex", optional: true),
    )

    script:
    def args = plink_ld_args ?: ''
    def args2 = plink_ld_args2 ?: ''
    def prefix = ""
    // define input string based on provided input files
    // in hierarchical order
    def input_command = ""
    if (bed) {
        input_command = "--bed ${bed} --bim ${bim} --fam ${fam}"
        prefix = output_prefix ?: id
    }
    else if (vcf) {
        input_command = "--vcf ${vcf}"
        prefix = output_prefix ?: id
    }
    else if (bcf) {
        input_command = "--bcf ${bcf}"
        prefix = output_prefix ?: id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }

    """
    plink \\
        ${input_command} \\
        --threads ${task.cpus} \\
        ${args} \\
        ${snpfile} \\
        --r2 ${args2} \\
        --out ${prefix}
    """

    stub:
    def prefix = ""
    // define input string based on provided input files
    // in hierarchical order
    def input_command = ""
    if (bed) {
        input_command = "--bed ${bed} --bim ${bim} --fam ${fam}"
        prefix = output_prefix ?: id
    }
    else if (vcf) {
        input_command = "--vcf ${vcf}"
        prefix = output_prefix ?: id
    }
    else if (bcf) {
        input_command = "--bcf ${bcf}"
        prefix = output_prefix ?: id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }
    """
    touch ${prefix}.ld
    touch ${prefix}.log
    touch ${prefix}.nosex
    """
}

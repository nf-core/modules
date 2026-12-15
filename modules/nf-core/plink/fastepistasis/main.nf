// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_FASTEPISTASIS {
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
        phe: Path?,
        plink_fastepistasis_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fepi: file("*.epi.cc"),
        fepisummary: file("*.epi.cc.summary", optional: true),
        flog: file("*.log"),
        fnosex: file("*.nosex", optional: true),
    )

    script:
    def args = plink_fastepistasis_args ?: ''
    def prefix = ""
    // define input string based on provided input files
    // in hierarchical order
    def input_command = ""
    if (bed) {
        input_command = "--bed ${bed} --bim ${bim} --fam ${fam}"
        prefix = output_prefix ?: id
    }
    else if (vcf) {
        input_command = "--vcf ${vcf} --pheno ${phe}"
        prefix = output_prefix ?: id
    }
    else if (bcf) {
        input_command = "--bcf ${bcf} --pheno ${phe}"
        prefix = output_prefix ?: id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }
    """
    plink \\
        ${input_command} \\
        --threads ${task.cpus} \\
        --fast-epistasis \\
        ${args} \\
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
        input_command = "--bcf ${bcf} --pheno ${phe}"
        prefix = output_prefix ?: id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }
    """
    touch ${prefix}.epi.cc
    touch ${prefix}.fepisummary
    touch ${prefix}.log
    touch ${prefix}.fnosex
    """
}

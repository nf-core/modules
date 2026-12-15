// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_GWAS {
    tag "${out_id}"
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
        vcf_id: String?,
        bcf_id: String?,
        plink_gwas_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: out_id,
        assoc: files("*.{assoc,qassoc}"),
        log: file("*.log"),
        nosex: file("*.nosex", optional: true),
    )

    script:
    def args = plink_gwas_args ?: ''
    def prefix = ""
    out_id = id
    // define input string based on provided input files
    // in hierarchical order
    def input_command = ""
    if (bed) {
        def pheno_arg = phe ? "--pheno ${phe}" : ""
        input_command = "--bed ${bed} --bim ${bim} --fam ${fam} ${pheno_arg}".trim()
        prefix = output_prefix ?: id
    }
    else if (vcf) {
        input_command = "--vcf ${vcf} --pheno ${phe}"
        prefix = output_prefix ?: "${vcf_id}"
        out_id = vcf_id
    }
    else if (bcf) {
        input_command = "--bcf ${bcf} --pheno ${phe}"
        prefix = output_prefix ?: "${bcf_id}"
        out_id = bcf_id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }

    """
    plink \\
        ${input_command} \\
        --threads ${task.cpus} \\
        --assoc \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = ""
    out_id = id
    // define input string based on provided input files
    // in hierarchical order
    def input_command = ""
    if (bed) {
        input_command = "--bed ${bed} --bim ${bim} --fam ${fam}"
        prefix = output_prefix ?: id
    }
    else if (vcf) {
        input_command = "--vcf ${vcf}"
        prefix = output_prefix ?: "${vcf_id}"
        out_id = vcf_id
    }
    else if (bcf) {
        input_command = "--bcf ${bcf} --pheno ${phe}"
        prefix = output_prefix ?: "${bcf_id}"
        out_id = bcf_id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }
    """
    touch ${prefix}.assoc
    touch ${prefix}.nosex
    touch ${prefix}.log
    """
}

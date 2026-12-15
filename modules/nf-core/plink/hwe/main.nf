// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_HWE {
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
        vcf_id: String?,
        bcf_id: String?,
        plink_hwe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: out_id,
        hwe: file("*.hwe"),
    )

    script:
    def args = plink_hwe_args ?: ''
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
        input_command = "--bcf ${bcf}"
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
        --hardy \\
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
        input_command = "--bcf ${bcf}"
        prefix = output_prefix ?: "${bcf_id}"
        out_id = bcf_id
    }
    else {
        log.error('ERROR: the input should be either plink native binary format, VCF or BCF')
    }
    """
    touch ${prefix}.hwe
    """
}

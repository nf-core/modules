// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAUGLYMPHATIC_CALC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alps: String?,
        apoe_e4: Integer?,
        trem2_r47h: Boolean,
        nlrp3: Boolean,
        tauglymphatic_calc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.{txt,json}"),
    )

    script:
    def args = tauglymphatic_calc_args ?: ''
    prefix = output_prefix ?: id
    def alps_arg = alps != null ? "--alps ${alps}" : ''
    def apoe_arg = apoe_e4 != null ? "--apoe-e4 ${apoe_e4}" : ''
    def trem2_arg = trem2_r47h ? '--trem2-r47h' : ''
    def nlrp3_arg = nlrp3 ? '--nlrp3' : ''
    def ext = (args.contains('--json') && !args.contains('--audit')) ? 'json' : 'txt'
    """
    tau-calc \\
        ${alps_arg} \\
        ${apoe_arg} \\
        ${trem2_arg} \\
        ${nlrp3_arg} \\
        ${args} \\
        > ${prefix}.${ext}
    """

    stub:
    def args = tauglymphatic_calc_args ?: ''
    prefix = output_prefix ?: id
    def ext = (args.contains('--json') && !args.contains('--audit')) ? 'json' : 'txt'
    """
    touch ${prefix}.${ext}
    """
}

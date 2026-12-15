// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MACS2_CALLPEAK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        ipbam: Path,
        controlbam: Path?,
        macs2_gsize: String,
        macs2_callpeak_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        peak: file("*.{narrowPeak,broadPeak}"),
        xls: file("*.xls"),
        gapped: file("*.gappedPeak", optional: true),
        bed: file("*.bed", optional: true),
        bdg: files("*.bdg", optional: true),
    )

    script:
    def args = macs2_callpeak_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()
    def format = single_end ? 'BAM' : 'BAMPE'
    def control = controlbam ? "--control ${controlbam}" : ''
    if (args_list.contains('--format')) {
        def format_idx = (0..<args_list.size()).findAll { i -> args_list[i] == '--format' }.toList()[0]
        format = args_list[format_idx + 1]
        args_list = (0..<args_list.size()).findAll { i -> i != format_idx && i != format_idx + 1 }.collect { i -> args_list[i] }.toList()
    }
    """
    macs2 \\
        callpeak \\
        ${args_list.join(' ')} \\
        --gsize ${macs2_gsize} \\
        --format ${format} \\
        --name ${prefix} \\
        --treatment ${ipbam} \\
        ${control}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gappedPeak
    touch ${prefix}.bed
    touch ${prefix}.bdg
    touch ${prefix}.narrowPeak
    touch ${prefix}.xls
    """
}

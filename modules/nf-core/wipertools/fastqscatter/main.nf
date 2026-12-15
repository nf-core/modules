// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WIPERTOOLS_FASTQSCATTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        num_splits: Integer,
        wipertools_fastqscatter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq_chunks: files("${out_folder}/*"),
    )

    script:
    def args = wipertools_fastqscatter_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()
    out_folder = (args_list.contains('--out_folder')
        ? args_list[args_list.indexOf('--out_folder') + 1]
        : (args_list.contains('-o') ? args_list[args_list.indexOf('-o') + 1] : 'chunks'))
    def out_folder_arg = (!args.contains('-o') && !args.contains('--out_folder')) ? "-o ${out_folder}" : ''
    """
    wipertools \\
        fastqscatter \\
        -f ${fastq} \\
        -n ${num_splits} \\
        -p ${prefix} \\
        ${args} ${out_folder_arg}
    """

    stub:
    def args = wipertools_fastqscatter_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()
    out_folder = (args_list.contains('--out_folder')
        ? args_list[args_list.indexOf('--out_folder') + 1]
        : (args_list.contains('-o') ? args_list[args_list.indexOf('-o') + 1] : 'chunks'))
    """
    mkdir ${out_folder}
    for i in {1..${num_splits}}
    do
        echo "" | gzip > ${out_folder}/${prefix}_\$i-of-${num_splits}_suffix.fastq.gz
    done
    """
}

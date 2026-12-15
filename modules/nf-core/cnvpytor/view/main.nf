// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVPYTOR_VIEW {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pytor_files: List<Path>,
        bin_sizes: String?,
        output_format: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: files("*.vcf", optional: true),
        tsv: files("*.tsv", optional: true),
        xls: files("*.xls", optional: true)
    )

    script:
    def output_suffix = output_format ?: 'vcf'
    def bins   = bin_sizes ?: '1000'
    def input  = pytor_files.join(" ")
    def prefix = output_prefix ?: id
    """

    python3 <<CODE
    import cnvpytor,os
    binsizes = "${bins}".split(" ")
    for binsize in binsizes:
        file_list = "${input}".split(" ")
        app = cnvpytor.Viewer(file_list, params={} )
        outputfile = "{}_{}.{}".format("${prefix}",binsize.strip(),"${output_suffix}")
        app.print_filename = outputfile
        app.bin_size = int(binsize)
        app.print_calls_file()
    CODE
    """

    stub:
    def output_suffix = output_format ?: 'vcf'
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${output_suffix}
    """
}

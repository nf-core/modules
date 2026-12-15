// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEMUXEM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_raw_gene_bc_matrices_h5: Path,
        input_hto_csv_file: Path,
        generate_gender_plot: String?,
        genome: String?,
        generate_diagnostic_plots: String?,
        demuxem_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        zarr: file("*_demux.zarr.zip"),
        out_zarr: file("*.out.demuxEM.zarr.zip"),
    )

    script:
    def args = demuxem_args ?: ''
    def prefix = output_prefix ?: id
    def generateGenderPlot = generate_gender_plot ? "--generate-gender-plot ${generate_gender_plot}" : ""
    def genome_file = genome ? "--genome ${genome}" : ""
    def diagnostic_plots = generate_diagnostic_plots ? "--generate-diagnostic-plots ${generate_diagnostic_plots}" : ""
    """
    demuxEM \\
        ${args} \\
        ${generateGenderPlot}\\
        ${genome_file}\\
        ${diagnostic_plots} \\
        ${input_raw_gene_bc_matrices_h5} \\
        ${input_hto_csv_file} \\
        ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.out.demuxEM.zarr.zip
    touch ${prefix}_demux.zarr.zip
    """
}

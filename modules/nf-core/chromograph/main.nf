// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHROMOGRAPH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        autozyg: Path?,
        coverage: Path?,
        exome: Path?,
        fracsnp: Path?,
        ideogram: Path?,
        regions: Path?,
        sites: Path?,
        chromograph_args: String?
    )

    output:
    record(
        id: id,
        plots: files("*.png", optional: true),
    )

    script:
    def args = chromograph_args ?: ''
    def autozyg_param = autozyg ? "--autozyg ${autozyg}" : ''
    def coverage_param = coverage ? "--coverage ${coverage}" : ''
    def exome_param = exome ? "--exom ${exome}" : ''
    def fracsnp_param = fracsnp ? "--fracsnp ${fracsnp}" : ''
    def ideogram_param = ideogram ? "--ideogram ${ideogram}" : ''
    def regions_param = regions ? "--regions ${regions}" : ''
    def sites_param = sites ? "--sites ${sites}" : ''

    """
    chromograph \\
        ${args} \\
        ${autozyg_param} \\
        ${coverage_param} \\
        ${exome_param} \\
        ${fracsnp_param} \\
        ${ideogram_param} \\
        ${regions_param} \\
        ${sites_param} \\
        --outd .

    """

    stub:
    def args = chromograph_args ?: ''
    euploidy = args.contains('-e') || args.contains('--euploid')

    """
    ${touchCmd(euploidy, autozyg)}
    ${touchCmd(euploidy, coverage)}
    ${touchCmd(euploidy, exome)}
    ${touchCmd(euploidy, fracsnp)}
    ${touchCmd(euploidy, ideogram)}
    ${touchCmd(euploidy, regions)}
    ${touchCmd(euploidy, sites)}

    """
}

// Helper function to generate touch commands
def touchCmd(euploidy: Boolean, input_file: Path?) -> String {
    def chrs = euploidy ? (1..22).collect { n -> "${n}" }.toList() + ['X', 'Y', 'M'] : ['1']
    return input_file ? chrs.collect { chr -> "touch ${input_file}_chr${chr}.png" }.join(' ') : ''
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EASYPQP_CONVERT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        id_file: Path,
        spectra: Path,
        unimod: Path?,
        easypqp_convert_args: String?
    )

    output:
    record(
        id: id,
        psmpkl: file("*.psmpkl"),
        peakpkl: file("*.peakpkl"),
    )

    script:
    def args = easypqp_convert_args ?: ''
    def unimod_arg = unimod ? "--unimod ${unimod}" : ''
    // Output basenames are derived from the spectra file by easypqp and must not be
    // changed: easypqp library pairs peak and PSM pickles to runs by this basename.
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export XDG_CACHE_HOME=\$PWD/.cache
    mkdir -p \$MPLCONFIGDIR \$XDG_CACHE_HOME

    easypqp convert \\
        --pepxml ${id_file} \\
        --spectra ${spectra} \\
        ${unimod_arg} \\
        ${args}
    """

    stub:
    def prefix = spectra.baseName
    """
    touch ${prefix}.psmpkl
    touch ${prefix}.peakpkl
    """
}

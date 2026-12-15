// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EASYPQP_LIBRARY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        psmpkl: Path,
        peakpkl: Path,
        easypqp_library_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        run_peaks: file("*_run_peaks.tsv", optional: true),
    )

    script:
    def args = easypqp_library_args ?: ''
    prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export XDG_CACHE_HOME=\$PWD/.cache
    mkdir -p \$MPLCONFIGDIR \$XDG_CACHE_HOME

    easypqp library \\
        --out ${prefix}.tsv \\
        ${args} \\
        ${psmpkl} ${peakpkl}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}

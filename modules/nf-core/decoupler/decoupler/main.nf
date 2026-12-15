// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DECOUPLER_DECOUPLER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mat: Path,
        net: Path,
        annot: Path?,
        decoupler_decoupler_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/run_decoupler.py", checkIfExists: true), 'run_decoupler.py'

    output:
    record(
        id: id,
        dc_estimate: files("*estimate_decoupler.tsv"),
        dc_pvals: files("*pvals_decoupler.tsv"),
        png: files("*estimate_decoupler_plot.png"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./run_decoupler.py '${mat.name}' '${net.name}' '${annot?.name ?: ''}' '${decoupler_decoupler_args ?: ''}' '${id}' '${prefix}'
    """

    stub:
    """
    touch deseq2_estimate_decoupler.tsv
    touch deseq2_pvals_decoupler.tsv
    touch deseq2_estimate_decoupler_plot.png
    """
}

// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KAIJU_MKFMI {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        nodes_dmp: Path,
        names_dmp: Path,
        keep_intermediate: Boolean,
        kaiju_mkfmi_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs nodes_dmp, 'nodes.dmp'
    stageAs names_dmp, 'names.dmp'

    output:
    record(
        id: id,
        fmi: files("*.{fmi,dmp}", includeInputs: true),
        bwt: file("*.bwt", optional: true),
        sa: file("*.sa", optional: true),
    )

    script:
    def args = kaiju_mkfmi_args ?: ''
    def prefix = output_prefix ?: id
    def run_cleanup = keep_intermediate ? "" : "rm -f *.{bwt,sa}"
    """
    kaiju-mkbwt \\
        ${args} \\
        -n ${task.cpus} \\
        -o ${prefix} \\
        ${fasta}

    kaiju-mkfmi ${prefix}

    ${run_cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    def run_cleanup = keep_intermediate ? "" : "rm -f *.{bwt,sa}"
    """
    touch ${prefix}.fmi
    touch ${prefix}.bwt
    touch ${prefix}.sa

    ${run_cleanup}
    """
}

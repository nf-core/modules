// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JVARKIT_WGSCOVERAGEPLOTTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        jvarkit_wgscoverageplotter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.svg"),
    )

    script:
    def args = jvarkit_wgscoverageplotter_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkdir -p TMP

    jvarkit -Xmx${task.memory.toGiga()}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP wgscoverageplotter \\
        -R ${fasta} \\
        ${args} \\
        ${bam} > "${prefix}.svg"

    rm -rf TMP
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.svg"
    """
}

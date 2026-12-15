// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LTRRETRIEVER_LAI {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        pass_list: Path,
        annotation_out: Path,
        monoploid_seqs: Path?,
        ltrretriever_lai_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.LAI.log"),
        lai_out: file("*.LAI.out", optional: true),
    )

    script:
    def args = ltrretriever_lai_args ?: ''
    def prefix = output_prefix ?: id
    def monoploid_param = monoploid_seqs ? "-mono ${monoploid_seqs}" : ''
    def lai_output_name = monoploid_seqs ? "${annotation_out}.${monoploid_seqs}.out.LAI" : "${annotation_out}.LAI"
    """
    LAI \\
        -genome ${fasta} \\
        -intact ${pass_list} \\
        -all ${annotation_out} \\
        -t ${task.cpus} \\
        ${monoploid_param} \\
        ${args} \\
        >| >(tee "${prefix}.LAI.log") \\
        || echo "LAI failed! See ${prefix}.LAI.log"

    mv \\
        ${lai_output_name} \\
        "${prefix}.LAI.out" \\
        || echo "LAI failed to estimate assembly index. See ${prefix}.LAI.log"
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.LAI.log"
    touch "${prefix}.LAI.out"
    """
}
